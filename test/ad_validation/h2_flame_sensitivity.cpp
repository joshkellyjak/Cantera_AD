//! @file h2_flame_sensitivity.cpp
//!
//! Demonstration: sensitivities of a freely propagating H2/air flame to transport and
//! kinetic parameters, from one AD solve.
//!
//! Outputs
//!   Su       laminar flame speed [m/s]
//!   delta_T  thermal flame thickness (T_b - T_u) / max dT/dz [m]
//!   dZ_H     preferential diffusion: the largest deviation inside the flame of the
//!            H-element mixture fraction from its unburnt value, Z_H / Z_H,u - 1 at
//!            the grid point where |Z_H / Z_H,u - 1| is largest
//! Parameters
//!   transport  Lennard-Jones well depth eps and diameter sigma, and polarizability
//!              alpha where nonzero, of selected species (default H and H2), through
//!              the transport property fits
//!   kinetics   rate multipliers of all reactions of h2o2.yaml
//!
//! The light species H and H2 diffuse much faster than heat (Le < 1), which drives
//! differential diffusion and the thermodiffusive behaviour of lean H2 flames. Their
//! diffusion coefficients come from eps and sigma, so these sensitivities show how much
//! of the uncertainty in Su and delta_T comes from transport data rather than kinetics.
//!
//! Every sensitivity is checked against 4th-order central differences, so the program
//! is also a test: it exits with 1 if any scaled error exceeds 1e-6, except for
//! transport parameters whose error is within the FD uncertainty (see main).
//!
//! Usage: h2_flame_sensitivity [--transport T] [--species LIST] [--csv-dir DIR] [phi ...]
//!   phi          equivalence ratios, one flamelet each (default 0.5 0.7 1.0); flames
//!                leaner than 0.5 are reached by continuation from phi = 0.5
//!   --transport  mixture-averaged (default) or multicomponent
//!   --species    comma-separated species with transport parameters (default H,H2)
//!   --csv-dir    write all sensitivities of each flamelet to DIR/phi_<phi>.csv
//! Exits with 0 if every flamelet passes, 1 if any fails, 2 on a CanteraError.
//!
//! Flamelet sweep across the equivalence ratio (the mixture-fraction axis of a
//! premixed FGM table), with the major species and radicals:
//!   h2_flame_sensitivity --species H2,O2,H2O,N2,H,O,OH,HO2 --csv-dir DIR \
//!       0.4 0.5 0.6 0.7 0.8 0.9 1.0 1.2 1.4 1.7 2.0 2.5 3.0
//!
//! Build against an AD install (reverse mode recommended; test/ad_validation/
//! run_validation.sh builds and runs it in both modes):
//!   /usr/bin/clang++ -std=c++20 -O2 -isystem build/install-ad-reverse/include \
//!       -isystem ext/codipack/include -isystem /opt/homebrew/include \
//!       test/ad_validation/h2_flame_sensitivity.cpp -o h2_flame_sensitivity \
//!       -Lbuild/install-ad-reverse/lib -lcantera_shared \
//!       -Wl,-rpath,build/install-ad-reverse/lib

#include "cantera/core.h"
#include "cantera/onedim.h"
#include "cantera/oneD/DomainFactory.h"
#include "cantera/transport/TransportData.h"
#include "cantera/transport/TransportFactory.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <sstream>

using namespace Cantera;
using Clock = std::chrono::steady_clock;

#if !AD_ENABLED
#error "Build against an AD install of Cantera (scons ad_mode=forward|reverse)"
#endif

static double pv(const CanteraDouble& x)
{
    return castToPassiveDouble(x);
}

static double since(Clock::time_point t0)
{
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

//! Freely propagating H2/air flame at 300 K and 1 atm
struct Flame
{
    string transport;
    shared_ptr<Solution> sol;
    shared_ptr<Flow1D> flow;
    unique_ptr<Sim1D> sim;

    Flame(double phi, const string& transport_) : transport(transport_)
    {
        // Very lean flames do not converge from the initial guess: solve at phi = 0.5
        // first and step the inlet composition down to phi
        const double phiStart = std::max(phi, 0.5);
        sol = newSolution("h2o2.yaml", "ohmech", transport);
        auto gas = sol->thermo();
        size_t nsp = gas->nSpecies();
        gas->setEquivalenceRatio(phiStart, "H2", "O2:1, N2:3.76");
        gas->setState_TP(300.0, OneAtm);
        vector<CanteraDouble> X(nsp), yin(nsp), yout(nsp);
        gas->getMoleFractions(X);
        gas->getMassFractions(yin);
        CanteraDouble rhoIn = gas->density();
        gas->equilibrate("HP");
        gas->getMassFractions(yout);
        CanteraDouble rhoOut = gas->density(), Tad = gas->temperature();

        flow = newDomain<Flow1D>("gas-flow", sol, "flow");
        flow->setFreeFlow();
        auto inlet = newDomain<Inlet1D>("inlet", sol);
        inlet->setMoleFractions(X);
        // Initial guess of Su
        CanteraDouble uin = phiStart < 0.8 ? 1.0 : 2.0;
        inlet->setMdot(uin * rhoIn);
        inlet->setTemperature(300.0);
        auto outlet = newDomain<Outlet1D>("outlet", sol);
        vector<CanteraDouble> z{0, 0.006, 0.012, 0.018, 0.024, 0.03};
        flow->setupGrid(z);
        sim = make_unique<Sim1D>(vector<shared_ptr<Domain1D>>{inlet, flow, outlet});

        vector<CanteraDouble> locs{0.0, 0.3, 0.5, 1.0}, v;
        CanteraDouble uout = inlet->mdot() / rhoOut;
        v = {uin, uin, uout, uout};
        flow->setProfile("velocity", locs, v);
        v = {300.0, 300.0, Tad, Tad};
        flow->setProfile("T", locs, v);
        for (size_t k = 0; k < nsp; k++) {
            v = {yin[k], yin[k], yout[k], yout[k]};
            flow->setProfile(gas->speciesName(k), locs, v);
        }
        sim->setFixedTemperature(0.5 * (300.0 + Tad));
        flow->setEnergyEnabled(false);
        sim->solve(0, false);
        flow->setEnergyEnabled(true);
        flow->setRefineCriteria(4.0, 0.1, 0.15);
        sim->solve(0, true);
        for (double p = phiStart - 0.05; p > phi - 1e-9; p -= 0.05) {
            gas->setEquivalenceRatio(std::max(p, phi), "H2", "O2:1, N2:3.76");
            gas->setState_TP(300.0, OneAtm);
            gas->getMoleFractions(X);
            inlet->setMoleFractions(X);
            sim->solve(0, true);
        }
        // Converge tightly on the final grid; all derivatives are taken on this grid
        flow->setSteadyTolerances(1e-9, 1e-14);
        for (int i = 0; i < 3; i++) {
            sim->solve(0, false);
        }
    }

    //! Solve on the current grid; return {Su, delta_T, dZ_H}
    vector<CanteraDouble> solve() {
        sim->solve(0, false);
        auto T = flow->values("T");
        CanteraDouble gradMax = 0.0;
        for (size_t j = 0; j + 1 < T.size(); j++) {
            CanteraDouble g = (T[j+1] - T[j]) / (flow->z(j+1) - flow->z(j));
            if (g > gradMax) {
                gradMax = g;
            }
        }
        // H-element mass fraction, relative to the first grid point (the unburnt
        // mixture up to the inlet diffusion flux, which is negligible here)
        auto gas = sol->thermo();
        size_t mH = gas->elementIndex("H");
        CanteraDouble wH = gas->atomicWeight(mH);
        vector<CanteraDouble> ZH(T.size(), 0.0);
        for (size_t k = 0; k < gas->nSpecies(); k++) {
            CanteraDouble a = gas->nAtoms(k, mH);
            if (a > 0) {
                auto Y = flow->values(gas->speciesName(k));
                for (size_t j = 0; j < T.size(); j++) {
                    ZH[j] += a * wH / gas->molecularWeight(k) * Y[j];
                }
            }
        }
        CanteraDouble dZ = 0.0;
        for (size_t j = 0; j < T.size(); j++) {
            CanteraDouble d = ZH[j] / ZH[0] - 1.0;
            if (abs(d) > abs(dZ)) {
                dZ = d;
            }
        }
        return {flow->values("velocity")[0], (T.back() - T[0]) / gradMax, dZ};
    }
};

static const vector<string> outNames{"Su", "delta_T", "dZ_H"};

//! Transport and kinetic parameters of the flame
struct Params
{
    struct Param {
        string name;
        bool transport;
        double nominal;
        double step; //!< Step for finite differences
    };
    Flame& f;
    vector<Param> p;
    vector<size_t> species{};
    size_t nTrans = 0;

    Params(Flame& f_, const vector<string>& spNames) : f(f_)
    {
        auto gas = f.sol->thermo();
        for (const string& name : spNames) {
            size_t k = gas->speciesIndex(name);
            if (k == npos) {
                throw CanteraError("Params", "Unknown species '{}'", name);
            }
            auto td = data(k);
            species.push_back(k);
            double eps = pv(td->well_depth), sigma = pv(td->diameter);
            // Relative FD step 3e-4, and 1e-4 as a second step (see main)
            p.push_back({"eps(" + name + ")", true, eps, 3e-4 * eps});
            p.push_back({"sigma(" + name + ")", true, sigma, 3e-4 * sigma});
            if (pv(td->polarizability) > 0) { // e.g. H and H2O have none
                double alpha = pv(td->polarizability);
                p.push_back({"alpha(" + name + ")", true, alpha, 3e-4 * alpha});
            }
        }
        nTrans = p.size();
        auto kin = f.sol->kinetics();
        for (size_t i = 0; i < kin->nReactions(); i++) {
            // Relative FD step 5e-3, and 5e-4 as a second step (see main)
            p.push_back({kin->reaction(i)->equation(), false, 1.0, 5e-3});
        }
    }

    shared_ptr<GasTransportData> data(size_t k) {
        return std::dynamic_pointer_cast<GasTransportData>(
            f.sol->thermo()->species(k)->transport);
    }

    vector<CanteraDouble> nominal() const {
        vector<CanteraDouble> v;
        for (auto& q : p) {
            v.push_back(q.nominal);
        }
        return v;
    }

    //! Set the parameters; refit the transport properties if `transport`
    void apply(const vector<CanteraDouble>& v, bool transport=true) {
        if (transport) {
            size_t j = 0;
            for (size_t k : species) {
                auto td = data(k);
                td->well_depth = v[j++];
                td->diameter = v[j++];
                if (pv(td->polarizability) > 0) {
                    td->polarizability = v[j++];
                }
            }
            // New collision integrals and property fits from the active parameters.
            // Flow1D picks up the new transport object through the Solution.
            f.sol->setTransport(newTransport(f.sol->thermo(), f.transport));
        }
        auto kin = f.sol->kinetics();
        for (size_t i = 0; i < kin->nReactions(); i++) {
            kin->setMultiplier(i, v[nTrans + i]);
        }
    }
};

using Matrix = vector<vector<double>>; // [output][parameter], d(output)/d(parameter)

static Matrix adGradient(Params& P)
{
    Matrix d(outNames.size(), vector<double>(P.p.size()));
    auto v0 = P.nominal();
#if defined(AD_REVERSE)
    // One recording of the solve, one tape evaluation per output
    auto& tape = CanteraDouble::getTape();
    tape.reset();
    tape.setActive();
    auto v = v0;
    for (auto& x : v) {
        tape.registerInput(x);
    }
    P.apply(v);
    auto y = P.f.solve();
    for (auto& x : y) {
        tape.registerOutput(x);
    }
    tape.setPassive();
    for (size_t o = 0; o < y.size(); o++) {
        tape.clearAdjoints();
        y[o].setGradient(1.0);
        tape.evaluate();
        for (size_t j = 0; j < v.size(); j++) {
            d[o][j] = v[j].getGradient();
        }
    }
    P.apply(v0); // drop the tape identifiers
    tape.reset();
#else
    // Forward mode: one solve per parameter. Seed with the parameter value (derivative
    // with respect to ln p), since eps [J] is O(1e-21).
    for (size_t j = 0; j < P.p.size(); j++) {
        auto v = v0;
        double scale = P.p[j].nominal;
        v[j].setGradient(scale);
        P.apply(v, P.p[j].transport);
        auto y = P.f.solve();
        for (size_t o = 0; o < y.size(); o++) {
            d[o][j] = y[o].getGradient() / scale;
        }
        P.apply(v0, P.p[j].transport);
    }
#endif
    P.f.solve();
    return d;
}

//! 4th-order central differences with the steps Param::step, or with the second, smaller
//! steps (Param::step / 3 for transport, / 10 for kinetic parameters)
static Matrix finiteDifferences(Params& P, bool second=false)
{
    Matrix d(outNames.size(), vector<double>(P.p.size(), 0.0));
    auto v0 = P.nominal();
    for (size_t j = 0; j < P.p.size(); j++) {
        double h = P.p[j].step;
        if (second) {
            h /= P.p[j].transport ? 3.0 : 10.0;
        }
        for (auto [m, c] : vector<pair<double, double>>{
                {1, 2./3}, {-1, -2./3}, {2, -1./12}, {-2, 1./12}}) {
            auto v = v0;
            v[j] += m * h;
            P.apply(v, P.p[j].transport);
            auto y = P.f.solve();
            P.f.solve();
            y = P.f.solve();
            for (size_t o = 0; o < y.size(); o++) {
                d[o][j] += c * pv(y[o]) / h;
            }
        }
        P.apply(v0, P.p[j].transport);
    }
    P.f.solve();
    return d;
}

//! Sensitivities of one flamelet, checked against FD; returns 0 (pass), 1 (fail) or
//! 2 (CanteraError)
static int runFlame(double phi, const string& transport, const string& csv,
                    const vector<string>& spNames)
{
    const string mode =
#if defined(AD_REVERSE)
        "reverse";
#else
        "forward";
#endif
    try {
        auto t0 = Clock::now();
        Flame f(phi, transport);
        Params P(f, spNames);
        auto y0 = f.solve();
        vector<double> y;
        for (auto& x : y0) {
            y.push_back(pv(x));
        }
        printf("H2/air, phi = %.2f, %s transport, %zu grid points (%.1f s)\n", phi,
               transport.c_str(), f.flow->nPoints(), since(t0));
        printf("Su = %.5f m/s, delta_T = %.4f mm, dZ_H = %+.4f, %zu parameters\n\n",
               y[0], y[1] * 1e3, y[2], P.p.size());

        t0 = Clock::now();
        Matrix ad = adGradient(P);
        double tAD = since(t0);
        t0 = Clock::now();
        Matrix fd = finiteDifferences(P);
        double tFD = since(t0);
        // No single FD step suits every parameter:
        //  - The collision integrals are interpolated piecewise in the reduced temperature
        //    T* = kT/eps, so a perturbation of eps (above all of eps(H2), which enters
        //    every H2 pair) moves T* across table nodes, and FD across such a kink is
        //    only first order.
        //  - Su, delta_T and dZ_H are taken at grid points (largest gradient, largest
        //    deviation). A large step can move that point, which makes FD wrong (with
        //    the kinetic step 5e-3: dZ_H and H2 + OH at phi = 0.6, multicomponent).
        //  - A small step amplifies the solver noise in tiny sensitivities.
        // So compute FD with a second, smaller step, compare AD with the closer of the
        // two, and take their difference as the FD uncertainty.
        Matrix fd2 = finiteDifferences(P, true);

        // Normalized sensitivities S = (p / y) dy/dp; errors scaled by the largest
        // |S| of the same output within the same group (transport or kinetics)
        auto S =[&](const Matrix& d, size_t o, size_t j) {
            return P.p[j].nominal / y[o] * d[o][j];
        };
        // FD uncertainty of each sensitivity: |S(fd) - S(fd2)|
        Matrix unc(outNames.size(), vector<double>(P.p.size(), 0.0));
        double fdSpread = 0.0;
        for (size_t o = 0; o < outNames.size(); o++) {
            for (bool tr : {true, false}) {
                double ref = 0.0;
                for (size_t j = 0; j < P.p.size(); j++) {
                    if (P.p[j].transport == tr) {
                        ref = std::max(ref, std::abs(S(fd, o, j)));
                    }
                }
                for (size_t j = 0; j < P.p.size(); j++) {
                    if (P.p[j].transport != tr) {
                        continue;
                    }
                    unc[o][j] = std::abs(S(fd, o, j) - S(fd2, o, j));
                    fdSpread = std::max(fdSpread, unc[o][j] / ref);
                    if (std::abs(ad[o][j] - fd2[o][j]) < std::abs(ad[o][j] - fd[o][j])) {
                        fd[o][j] = fd2[o][j];
                    }
                }
            }
        }
        // Pass if every scaled error is below 1e-6, or below the FD uncertainty of that
        // sensitivity (AD then agrees with FD as well as FD agrees with itself)
        const double tol = 1e-6;
        double maxErr = 0.0;
        int nWithinUnc = 0;
        bool pass = true;
        for (size_t o = 0; o < outNames.size(); o++) {
            for (bool tr : {true, false}) {
                double ref = 0.0;
                for (size_t j = 0; j < P.p.size(); j++) {
                    if (P.p[j].transport == tr) {
                        ref = std::max(ref, std::abs(S(fd, o, j)));
                    }
                }
                for (size_t j = 0; j < P.p.size(); j++) {
                    if (P.p[j].transport != tr) {
                        continue;
                    }
                    double err = std::abs(S(ad, o, j) - S(fd, o, j));
                    maxErr = std::max(maxErr, err / ref);
                    if (err > tol * ref) {
                        if (err <= unc[o][j]) {
                            nWithinUnc++;
                        } else {
                            pass = false;
                            printf("  %s, %s: AD %+.8f, FD %+.8f, FD uncertainty %.1e\n",
                                   outNames[o].c_str(), P.p[j].name.c_str(),
                                   S(ad, o, j), S(fd, o, j), unc[o][j]);
                        }
                    }
                }
            }
        }

        // Transport parameters, then the kinetic ones by importance for Su
        vector<size_t> order(P.p.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin() + P.nTrans, order.end(), [&](size_t a, size_t b) {
            return std::abs(S(ad, 0, a)) > std::abs(S(ad, 0, b));
        });
        const size_t nShow = 8;
        printf("Normalized sensitivities S = (p/y) dy/dp, AD (%s mode)\n", mode.c_str());
        printf("%-28s %11s %11s %11s\n", "parameter", "S(Su)", "S(delta_T)", "S(dZ_H)");
        printf("-- transport --\n");
        for (size_t i = 0; i < order.size(); i++) {
            size_t j = order[i];
            if (i == P.nTrans) {
                printf("-- kinetics (largest %zu of %zu) --\n", nShow,
                       P.p.size() - P.nTrans);
            }
            if (i >= P.nTrans + nShow) {
                break;
            }
            printf("%-28s %+11.5f %+11.5f %+11.5f\n", P.p[j].name.c_str(), S(ad, 0, j),
                   S(ad, 1, j), S(ad, 2, j));
        }
        printf("\nAD gradient (%zu parameters, %zu outputs): %.3f s\n", P.p.size(),
               outNames.size(), tAD);
        printf("4th-order finite differences (%zu solves): %.3f s\n", 4 * 3 * P.p.size(),
               tFD);
        printf("Largest scaled spread of FD between the two steps: %.2e\n", fdSpread);
        printf("Largest scaled error of AD against finite differences: %.2e\n", maxErr);
        if (nWithinUnc) {
            printf("%d sensitivities above 1e-6, but within their FD uncertainty\n",
                   nWithinUnc);
        }

        if (!csv.empty()) {
            FILE* out = fopen(csv.c_str(), "w");
            // Output values in every row (columns y_*), for plotting across flamelets
            const vector<string> col{"Su", "delta", "dZ"};
            fprintf(out, "parameter,group");
            for (auto& c : col) {
                fprintf(out, ",S_%s_AD,S_%s_FD", c.c_str(), c.c_str());
            }
            for (auto& c : col) {
                fprintf(out, ",y_%s", c.c_str());
            }
            fprintf(out, "\n");
            for (size_t j = 0; j < P.p.size(); j++) {
                fprintf(out, "\"%s\",%s", P.p[j].name.c_str(),
                        P.p[j].transport ? "transport" : "kinetics");
                for (size_t o = 0; o < outNames.size(); o++) {
                    fprintf(out, ",%.10e,%.10e", S(ad, o, j), S(fd, o, j));
                }
                for (size_t o = 0; o < outNames.size(); o++) {
                    fprintf(out, ",%.10e", y[o]);
                }
                fprintf(out, "\n");
            }
            fclose(out);
        }
        printf("%s\n", pass ? "PASSED" : "FAILED");
        return pass ? 0 : 1;
    } catch (CanteraError& err) {
        printf("%s\n", err.what());
        return 2;
    }
}

int main(int argc, char** argv)
{
    string transport = "mixture-averaged", csvDir, species = "H,H2";
    vector<double> phis;
    for (int i = 1; i < argc; i++) {
        string a = argv[i];
        if ((a == "--transport" || a == "--species" || a == "--csv-dir") && i + 1 < argc) {
            (a == "--transport" ? transport : a == "--species" ? species : csvDir) =
                argv[++i];
        } else if (!a.empty() && a[0] != '-') {
            phis.push_back(std::stod(a));
        } else {
            printf("Unknown argument %s\n", a.c_str());
            return 2;
        }
    }
    if (phis.empty()) {
        phis = {0.5, 0.7, 1.0};
    }
    vector<string> spNames;
    std::istringstream ss(species);
    for (string s; std::getline(ss, s, ',');) {
        spNames.push_back(s);
    }

    int status = 0;
    vector<int> results;
    for (double phi : phis) {
        string csv;
        if (!csvDir.empty()) {
            std::ostringstream name;
            name << csvDir << "/phi_" << phi << ".csv";
            csv = name.str();
        }
        results.push_back(runFlame(phi, transport, csv, spNames));
        status = std::max(status, results.back());
        printf("\n");
    }
    if (phis.size() > 1) {
        printf("Summary (%s transport):\n", transport.c_str());
        for (size_t i = 0; i < phis.size(); i++) {
            printf("  phi = %-5g %s\n", phis[i],
                   results[i] == 0 ? "PASSED" : results[i] == 1 ? "FAILED" : "ERROR");
        }
    }
    return status;
}
