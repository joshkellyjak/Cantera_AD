//! @file solver_validation.cpp
//!
//! Checks of the linear and steady-state solvers in an AD (CoDiPack) build:
//!   band     derivatives of banded and sparse direct solves with respect to all elements of A and b,
//!            against x = A^-1 b => dx = A^-1 (db - dA x)
//!   flame    derivatives of a freely propagating H2/air flame with respect to inlet
//!            conditions and pressure, against finite differences
//!
//! Usage: solver_validation [band|flame <linear solver> <transport model>]

#include "cantera/core.h"
#include "cantera/onedim.h"
#include "cantera/oneD/DomainFactory.h"
#include "cantera/numerics/BandMatrix.h"
#include "cantera/numerics/SystemJacobianFactory.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>

// A normal build can be used to run the flame without derivatives, as a reference
using namespace Cantera;

#if AD_ENABLED
static int band(size_t n, size_t kl, size_t ku, size_t nrhs, bool sparse)
{
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    vector<double> a(n * n, 0.0), b(n * nrhs);
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (i + ku >= j && i <= j + kl) {
                a[i*n + j] = dist(gen) * (i == j ? 0.01 : 1.0); // force pivoting
            }
        }
    }
    for (auto& v : b) {
        v = dist(gen);
    }

    // Reference: dense inverse by Gauss-Jordan elimination with partial pivoting
    vector<double> m(a), inv(n * n, 0.0);
    for (size_t i = 0; i < n; i++) {
        inv[i*n + i] = 1.0;
    }
    for (size_t k = 0; k < n; k++) {
        size_t p = k;
        for (size_t i = k; i < n; i++) {
            if (std::abs(m[i*n + k]) > std::abs(m[p*n + k])) {
                p = i;
            }
        }
        for (size_t j = 0; j < n; j++) {
            std::swap(m[k*n + j], m[p*n + j]);
            std::swap(inv[k*n + j], inv[p*n + j]);
        }
        double d = m[k*n + k];
        for (size_t j = 0; j < n; j++) {
            m[k*n + j] /= d;
            inv[k*n + j] /= d;
        }
        for (size_t i = 0; i < n; i++) {
            double f = m[i*n + k];
            if (i == k) {
                continue;
            }
            for (size_t j = 0; j < n; j++) {
                m[i*n + j] -= f * m[k*n + j];
                inv[i*n + j] -= f * inv[k*n + j];
            }
        }
    }
    vector<double> xref(n * nrhs, 0.0);
    for (size_t r = 0; r < nrhs; r++) {
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                xref[r*n + i] += inv[i*n + j] * b[r*n + j];
            }
        }
    }

    vector<CanteraDouble> aa(a.begin(), a.end()), ba(b.begin(), b.end()), x;
    // Solve through a copy of the factored matrix, to check that copies are complete
    auto solve = [&]() {
        if (sparse) {
            auto jac = newSystemJacobian("eigen-sparse-direct");
            jac->initialize(n);
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++) {
                    if (i + ku >= j && i <= j + kl) {
                        jac->setValue(i, j, aa[i*n + j]);
                    }
                }
            }
            jac->updateTransient(0.0, vector<int>(n, 0));
            x = ba;
            for (size_t r = 0; r < nrhs; r++) {
                auto xr = span<CanteraDouble>(x).subspan(r * n, n);
                jac->solve(xr, xr);
            }
            return;
        }
        BandMatrix A(n, kl, ku);
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                if (i + ku >= j && i <= j + kl) {
                    A(i, j) = aa[i*n + j];
                }
            }
        }
        A.factor();
        BandMatrix B(A);
        x = ba;
        B.solve(x, nrhs, n);
    };

    double errx = 0.0, errd = 0.0, scale = 0.0;
    for (size_t r = 0; r < nrhs; r++) {
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                scale = std::max(scale, std::abs(inv[i*n+j])
                                 * std::max(1.0, std::abs(xref[r*n+j])));
            }
        }
    }
    // Reference derivatives of x[out, r]
    auto refA = [&](size_t r, size_t o, size_t i, size_t j) {
        return -inv[o*n + i] * xref[r*n + j];
    };
#if defined(AD_FORWARD)
    auto check = [&](CanteraDouble& in, auto&& ref) {
        in.setGradient(1.0);
        solve();
        in.setGradient(0.0);
        for (size_t r = 0; r < nrhs; r++) {
            for (size_t o = 0; o < n; o++) {
                errd = std::max(errd, std::abs(x[r*n+o].getGradient() - ref(r, o)));
            }
        }
    };
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (i + ku >= j && i <= j + kl) {
                check(aa[i*n+j], [&](size_t r, size_t o) { return refA(r, o, i, j); });
            }
        }
    }
    for (size_t k = 0; k < n * nrhs; k++) {
        check(ba[k], [&](size_t r, size_t o) {
            return k / n == r ? inv[o*n + k % n] : 0.0; });
    }
#else
    auto& tape = CanteraDouble::getTape();
    for (size_t r = 0; r < nrhs; r++) {
        for (size_t o = 0; o < n; o++) {
            tape.reset();
            tape.setActive();
            for (auto& v : aa) {
                tape.registerInput(v);
            }
            for (auto& v : ba) {
                tape.registerInput(v);
            }
            solve();
            tape.registerOutput(x[r*n + o]);
            tape.setPassive();
            x[r*n + o].setGradient(1.0);
            tape.evaluate();
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++) {
                    double ref = (i + ku >= j && i <= j + kl) ? refA(r, o, i, j) : 0.0;
                    errd = std::max(errd, std::abs(aa[i*n+j].getGradient() - ref));
                }
            }
            for (size_t k = 0; k < n * nrhs; k++) {
                double ref = k / n == r ? inv[o*n + k % n] : 0.0;
                errd = std::max(errd, std::abs(ba[k].getGradient() - ref));
            }
        }
    }
    tape.reset();
#endif
    for (size_t k = 0; k < n * nrhs; k++) {
        errx = std::max(errx, std::abs(x[k].getValue() - xref[k]));
    }
    bool ok = errx / scale < 1e-11 && errd / scale < 1e-11;
    printf("%s n=%zu kl=%zu ku=%zu nrhs=%zu: value err %.1e, derivative err %.1e  %s\n",
           sparse ? "sparse" : "band  ", n, kl, ku, nrhs, errx / scale, errd / scale, ok ? "OK" : "FAIL");
    return !ok;
}
#endif

struct Flame {
    shared_ptr<Solution> sol;
    shared_ptr<Flow1D> flow;
    shared_ptr<Inlet1D> inlet;
    unique_ptr<Sim1D> sim;

    Flame(const string& solver, const string& transport) {
        sol = newSolution("h2o2.yaml", "ohmech", transport);
        auto gas = sol->thermo();
        size_t nsp = gas->nSpecies();
        gas->setState_TPX(300.0, OneAtm, "H2:2, O2:1, N2:3.76");
        vector<CanteraDouble> X(nsp), yin(nsp), yout(nsp);
        gas->getMoleFractions(X);
        gas->getMassFractions(yin);
        CanteraDouble rhoIn = gas->density();
        gas->equilibrate("HP");
        gas->getMassFractions(yout);
        CanteraDouble rhoOut = gas->density(), Tad = gas->temperature();
        flow = newDomain<Flow1D>("gas-flow", sol, "flow");
        flow->setFreeFlow();
        vector<CanteraDouble> z{0, 0.006, 0.012, 0.018, 0.024, 0.03};
        flow->setupGrid(z);
        inlet = newDomain<Inlet1D>("inlet", sol);
        inlet->setMoleFractions(X);
        inlet->setMdot(2.0 * rhoIn);
        inlet->setTemperature(300.0);
        auto outlet = newDomain<Outlet1D>("outlet", sol);
        vector<shared_ptr<Domain1D>> domains{inlet, flow, outlet};
        sim = make_unique<Sim1D>(domains);
        sim->setLinearSolver(newSystemJacobian(solver));
        vector<CanteraDouble> locs{0.0, 0.3, 0.5, 1.0}, v;
        CanteraDouble uout = inlet->mdot() / rhoOut;
        v = {2.0, 2.0, uout, uout};
        flow->setProfile("velocity", locs, v);
        v = {300.0, 300.0, Tad, Tad};
        flow->setProfile("T", locs, v);
        for (size_t i = 0; i < nsp; i++) {
            v = {yin[i], yin[i], yout[i], yout[i]};
            flow->setProfile(gas->speciesName(i), locs, v);
        }
        flow->setRefineCriteria(4.0, 0.15, 0.2);
        sim->setFixedTemperature(0.5 * (300.0 + Tad));
        flow->setEnergyEnabled(false);
        sim->solve(0, false);
        flow->setEnergyEnabled(true);
        sim->solve(0, true);
        flow->setSteadyTolerances(1e-9, 1e-14);
        // Converge tightly on the final grid
        for (int i = 0; i < 5; i++) {
            sim->solve(0, false);
        }
    }

    //! Set inlet temperature, pressure, and moles of O2 per mole of H2 / 2
    void set(const vector<CanteraDouble>& p) {
        vector<CanteraDouble> X(sol->thermo()->nSpecies(), 0.0);
        X[sol->thermo()->speciesIndex("H2")] = 2.0;
        X[sol->thermo()->speciesIndex("O2")] = p[2];
        X[sol->thermo()->speciesIndex("N2")] = 3.76;
        inlet->setTemperature(p[0]);
        inlet->setMoleFractions(X);
        flow->setPressure(p[1]);
    }

    CanteraDouble speed() {
        return flow->values("velocity")[0];
    }
};

//! Derivatives of the flame speed and of the temperature at 1/2 of the grid with respect
//! to the inlet temperature, the pressure, and the inlet O2 mole number, from a single
//! solve on a fixed grid, compared to 4th-order central differences.
static int flame(const string& solver, const string& transport)
{
    auto t0 = std::chrono::steady_clock::now();
    Flame f(solver, transport);
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };
    printf("flame %s, %s: %zu points, Su = %.8f m/s, %.1f s\n", solver.c_str(),
           transport.c_str(), f.flow->nPoints(), castToPassiveDouble(f.speed()), elapsed());
    const size_t nOut = 2;
    const vector<double> p0{300.0, 101325.0, 1.0};
    const vector<double> step{0.5, 100.0, 2e-3};
    const vector<string> names{"T_inlet", "pressure", "n_O2"};
    size_t mid = f.flow->nPoints() / 2;
    auto run = [&](const vector<CanteraDouble>& p, int nSolve) {
        f.set(p);
        for (int i = 0; i < nSolve; i++) {
            f.sim->solve(0, false);
        }
        return vector<CanteraDouble>{f.speed(), f.flow->values("T")[mid]};
    };
    vector<vector<double>> fd(nOut, vector<double>(p0.size())), ad(fd);
    for (size_t j = 0; j < p0.size(); j++) {
        for (auto [m, c] : vector<pair<double, double>>{
                {1, 2./3}, {-1, -2./3}, {2, -1./12}, {-2, 1./12}}) {
            vector<CanteraDouble> p(p0.begin(), p0.end());
            p[j] += m * step[j];
            auto y = run(p, 6);
            for (size_t o = 0; o < nOut; o++) {
                fd[o][j] += c * castToPassiveDouble(y[o]) / step[j];
            }
        }
    }
    run(vector<CanteraDouble>(p0.begin(), p0.end()), 6);
    double tFD = elapsed();
#if defined(AD_FORWARD)
    for (size_t j = 0; j < p0.size(); j++) {
        vector<CanteraDouble> p(p0.begin(), p0.end());
        p[j].setGradient(1.0);
        auto y = run(p, 1);
        for (size_t o = 0; o < nOut; o++) {
            ad[o][j] = y[o].getGradient();
        }
    }
#elif AD_ENABLED
    auto& tape = CanteraDouble::getTape();
    // The second recording checks that nothing is left over from the first one
    for (int rep = 0; rep < 2; rep++) {
        tape.reset();
        tape.setActive();
        vector<CanteraDouble> p(p0.begin(), p0.end());
        for (auto& v : p) {
            tape.registerInput(v);
        }
        auto y = run(p, 1);
        for (auto& v : y) {
            tape.registerOutput(v);
        }
        tape.setPassive();
        for (size_t o = 0; o < nOut; o++) {
            tape.clearAdjoints();
            y[o].setGradient(1.0);
            tape.evaluate();
            for (size_t j = 0; j < p0.size(); j++) {
                ad[o][j] = p[j].getGradient();
            }
        }
        printf("  tape %.1f MB\n", tape.getTapeValues().getUsedMemorySize() / 1e6);
    }
    tape.reset();
#else
    ad = fd;
#endif
    int failures = 0;
    for (size_t o = 0; o < nOut; o++) {
        for (size_t j = 0; j < p0.size(); j++) {
            double err = std::abs(ad[o][j] / fd[o][j] - 1.0);
            bool ok = err < 1e-5;
            failures += !ok;
            printf("  d(%s)/d(%s): AD %.12e  FD %.12e  err %.1e  %s\n",
                   o ? "T_mid" : "Su", names[j].c_str(), ad[o][j], fd[o][j], err,
                   ok ? "OK" : "FAIL");
        }
    }
    printf("  AD %.2f s, total %.1f s\n", elapsed() - tFD, elapsed());
    return failures ? 1 : 0;
}

int main(int argc, char** argv)
{
    string what = argc > 1 ? argv[1] : "band";
    try {
        if (what == "flame") {
            return flame(argc > 2 ? argv[2] : "banded-direct",
                         argc > 3 ? argv[3] : "mixture-averaged");
        }
#if !AD_ENABLED
        return 0;
#else
        int failures = 0;
        for (bool sparse : {false, true}) {
            failures += band(1, 0, 0, 1, sparse) + band(12, 2, 3, 1, sparse)
                + band(30, 5, 2, 2, sparse) + band(25, 7, 7, 1, sparse)
                + band(8, 7, 7, 3, sparse);
        }
        printf("%s\n", failures ? "FAILED" : "PASSED");
        return failures ? 1 : 0;
#endif
    } catch (CanteraError& err) {
        printf("%s\n", err.what());
        return 2;
    }
}
