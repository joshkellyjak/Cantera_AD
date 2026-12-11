//! @file parameter_sensitivity.cpp
//!
//! Derivatives of a freely propagating flame with respect to model parameters, in AD
//! (CoDiPack) and normal builds of Cantera:
//!
//!   prepare   Solve the flame with grid refinement and write the grid and solution,
//!             so that every build and every run starts from the same converged state.
//!   validate  AD derivatives of the flame speed Su and of T at the middle grid point
//!             with respect to
//!               - all reaction rate multipliers (Kinetics::setMultiplier),
//!               - A, b and Ea of selected elementary Arrhenius reactions,
//!               - Lennard-Jones well depth and diameter, and polarizability, of
//!                 selected species (through the transport property fits),
//!             against 4th-order central differences. In reverse mode, all gradients
//!             come from one recording and one tape evaluation per output.
//!   timing    Run times of plain solves, forward and reverse AD, and finite
//!             differences with respect to the rate multipliers.
//!   adjoint   (normal build) Sensitivities of Su to the rate multipliers from
//!             Sim1D::solveAdjoint, as in FreeFlame.get_flame_speed_reaction_sensitivities
//!             in Python, compared with the AD gradient written by `validate`.
//!
//! Usage:
//!   parameter_sensitivity prepare  <case> <solver> <transport> <state>
//!   parameter_sensitivity validate <case> <solver> <transport> <state> <out> [<compare>]
//!   parameter_sensitivity timing   <case> <solver> <transport> <state> <csv> <reps> [<repsAll>]
//!   parameter_sensitivity adjoint  <case> <solver> <transport> <state> <ad> <csv> <reps>
//!
//! <case> is h2 (h2o2.yaml, H2/air, phi = 1) or ch4 (gri30.yaml, CH4/air, phi = 1).
//!
//! test/ad_validation/run_validation.sh runs `prepare`, then `validate` in forward and
//! reverse mode (reverse compared with forward), and `adjoint` if there is a normal
//! build in build/install-double. Run `timing` by hand, with a binary for each build
//! and the same <state>, e.g. for 5 repetitions:
//!   parameter_sensitivity_<build> timing h2 banded-direct mixture-averaged \
//!       state_h2_mixture-averaged.txt timing.csv 5

#include "cantera/core.h"
#include "cantera/onedim.h"
#include "cantera/oneD/DomainFactory.h"
#include "cantera/numerics/SystemJacobianFactory.h"
#include "cantera/kinetics/Arrhenius.h"
#include "cantera/kinetics/Reaction.h"
#include "cantera/transport/TransportData.h"
#include "cantera/transport/TransportFactory.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <sys/resource.h>

using namespace Cantera;
using Clock = std::chrono::steady_clock;

#if defined(AD_FORWARD)
static const string buildName = "forward";
#elif defined(AD_REVERSE)
// PS_PREACCUMULATE=1 preaccumulates the recorded residual evaluation of the implicit
// function theorem (SteadyStateSystem::setADPreaccumulation(true)); off by default
static const bool preaccumulate = getenv("PS_PREACCUMULATE")
                                  && string(getenv("PS_PREACCUMULATE")) == "1";
static const string buildName = preaccumulate ? "reverse-preacc" : "reverse";
#else
static const string buildName = "double";
#endif

//! Peak resident memory of the process [MB]
static double peakRssMB()
{
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#if defined(__APPLE__)
    return ru.ru_maxrss / 1048576.0; // bytes
#else
    return ru.ru_maxrss / 1024.0; // kB
#endif
}

static double since(Clock::time_point t0)
{
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

static double pv(const CanteraDouble& x)
{
    return castToPassiveDouble(x);
}

//! Access to the solution vector
struct Sim : public Sim1D
{
    using Sim1D::Sim1D;
    vector<CanteraDouble>& state() {
        return *m_state;
    }
};

struct Case
{
    string name, mech, phase, reactants;
    double uin; //!< Initial guess of the inlet velocity [m/s]
};

static Case getCase(const string& name)
{
    if (name == "h2") {
        return {"h2", "h2o2.yaml", "ohmech", "H2:2, O2:1, N2:3.76", 2.0};
    } else if (name == "ch4") {
        return {"ch4", "gri30.yaml", "gri30", "CH4:1, O2:2, N2:7.52", 0.4};
    }
    throw CanteraError("getCase", "Unknown case '{}'", name);
}

struct Flame
{
    Case c;
    string transport;
    shared_ptr<Solution> sol;
    shared_ptr<Flow1D> flow;
    shared_ptr<Inlet1D> inlet;
    unique_ptr<Sim> sim;
    size_t mid = 0;

    //! Set up the flame. Without a state file, solve it from an initial guess with grid
    //! refinement. With one, start from the grid and solution in the file.
    Flame(const Case& c_, const string& solver, const string& transport_,
          const string& stateFile="") : c(c_), transport(transport_)
    {
        sol = newSolution(c.mech, c.phase, transport);
        auto gas = sol->thermo();
        size_t nsp = gas->nSpecies();
        gas->setState_TPX(300.0, OneAtm, c.reactants);
        vector<CanteraDouble> X(nsp), yin(nsp), yout(nsp);
        gas->getMoleFractions(X);
        gas->getMassFractions(yin);
        CanteraDouble rhoIn = gas->density();
        gas->equilibrate("HP");
        gas->getMassFractions(yout);
        CanteraDouble rhoOut = gas->density(), Tad = gas->temperature();
        flow = newDomain<Flow1D>("gas-flow", sol, "flow");
        flow->setFreeFlow();
        // Not needed with the fix of the Flow1D constructor (which did not set
        // m_do_multicomponent, so a flow made from a multicomponent Solution used
        // mixture-averaged diffusion fluxes; also upstream), but harmless
        flow->setTransportModel(transport);
        inlet = newDomain<Inlet1D>("inlet", sol);
        inlet->setMoleFractions(X);
        inlet->setMdot(c.uin * rhoIn);
        inlet->setTemperature(300.0);
        auto outlet = newDomain<Outlet1D>("outlet", sol);
        vector<CanteraDouble> z{0, 0.006, 0.012, 0.018, 0.024, 0.03};
        vector<CanteraDouble> x;
        CanteraDouble Tfix = 0.5 * (300.0 + Tad);
        if (!stateFile.empty()) {
            std::ifstream in(stateFile);
            if (!in) {
                throw CanteraError("Flame", "Cannot read '{}'", stateFile);
            }
            size_t np, n;
            double v;
            in >> np;
            z.resize(np);
            for (auto& zz : z) {
                in >> v;
                zz = v;
            }
            in >> v;
            Tfix = v;
            in >> n;
            x.resize(n);
            for (auto& xx : x) {
                in >> v;
                xx = v;
            }
        }
        flow->setupGrid(z);
        vector<shared_ptr<Domain1D>> domains{inlet, flow, outlet};
        sim = make_unique<Sim>(domains);
        sim->setLinearSolver(newSystemJacobian(solver));
#if defined(AD_REVERSE)
        sim->setADPreaccumulation(preaccumulate);
#endif
        flow->setRefineCriteria(4.0, 0.15, 0.2);
        if (stateFile.empty()) {
            vector<CanteraDouble> locs{0.0, 0.3, 0.5, 1.0}, v;
            CanteraDouble uout = inlet->mdot() / rhoOut;
            v = {c.uin, c.uin, uout, uout};
            flow->setProfile("velocity", locs, v);
            v = {300.0, 300.0, Tad, Tad};
            flow->setProfile("T", locs, v);
            for (size_t i = 0; i < nsp; i++) {
                v = {yin[i], yin[i], yout[i], yout[i]};
                flow->setProfile(gas->speciesName(i), locs, v);
            }
            sim->setFixedTemperature(Tfix);
            flow->setEnergyEnabled(false);
            sim->solve(0, false);
            flow->setEnergyEnabled(true);
            sim->solve(0, true);
        } else {
            if (x.size() != sim->size()) {
                throw CanteraError("Flame", "State file has {} values, expected {}",
                                   x.size(), sim->size());
            }
            flow->setEnergyEnabled(true);
            sim->setInitialGuess(x);
            // Finds the existing grid point with T = Tfix; adds no point
            sim->setFixedTemperature(Tfix);
            if (sim->size() != x.size()) {
                throw CanteraError("Flame", "Fixed temperature point not found");
            }
        }
        flow->setSteadyTolerances(1e-9, 1e-14);
        // Converge tightly on the final grid
        for (int i = 0; i < (stateFile.empty() ? 5 : 2); i++) {
            sim->solve(0, false);
        }
        mid = flow->nPoints() / 2;
    }

    void save(const string& file) {
        FILE* f = fopen(file.c_str(), "w");
        fprintf(f, "%zu\n", flow->nPoints());
        for (size_t j = 0; j < flow->nPoints(); j++) {
            fprintf(f, "%.17g\n", pv(flow->z(j)));
        }
        fprintf(f, "%.17g\n%zu\n", pv(sim->fixedTemperature()), sim->size());
        for (auto& v : sim->state()) {
            fprintf(f, "%.17g\n", pv(v));
        }
        fclose(f);
    }

    CanteraDouble speed() {
        return flow->values("velocity")[0];
    }

    //! Index of the flame speed (velocity at the first grid point) in the solution vector
    size_t speedIndex() {
        return flow->loc() + flow->index(flow->componentIndex("velocity"), 0);
    }

    //! Solve nSolve times on the current grid; return Su and T at the middle point
    vector<CanteraDouble> run(int nSolve) {
        for (int i = 0; i < nSolve; i++) {
            sim->solve(0, false);
        }
        return {speed(), flow->values("T")[mid]};
    }
};

static const vector<string> outNames{"Su", "T_mid"};

//! Model parameters of a flame, applied through the public C++ API
struct Params
{
    enum Class { Mult, Arr, Trans };
    struct Param {
        Class cls;
        string name;
        double nominal;
        double scale; //!< Reference value for normalized sensitivities
        double step; //!< Step for finite differences
    };
    Flame& f;
    vector<Param> p;
    vector<size_t> rxns; //!< Reactions whose Arrhenius parameters are inputs
    vector<size_t> species; //!< Species whose transport parameters are inputs

    Params(Flame& f_, const vector<string>& equations, const vector<string>& spNames,
           double relStep, double transStep) : f(f_)
    {
        auto kin = f.sol->kinetics();
        auto gas = f.sol->thermo();
        for (size_t i = 0; i < kin->nReactions(); i++) {
            p.push_back({Mult, fmt::format("k{}: {}", i, kin->reaction(i)->equation()),
                         1.0, 1.0, relStep});
        }
        for (auto& eq : equations) {
            size_t i = 0;
            for (; i < kin->nReactions(); i++) {
                if (kin->reaction(i)->equation() == eq) {
                    break;
                }
            }
            if (i == kin->nReactions()) {
                throw CanteraError("Params", "Reaction '{}' not found", eq);
            }
            auto rate = std::dynamic_pointer_cast<ArrheniusRate>(kin->reaction(i)->rate());
            if (!rate || kin->reaction(i)->usesThirdBody()) {
                throw CanteraError("Params", "'{}' is not an elementary Arrhenius "
                                   "reaction", eq);
            }
            rxns.push_back(i);
            double A = pv(rate->preExponentialFactor());
            double b = pv(rate->temperatureExponent());
            double Ea = pv(rate->activationEnergy());
            p.push_back({Arr, fmt::format("A({})", eq), A, A, relStep * A});
            p.push_back({Arr, fmt::format("b({})", eq), b, 1.0, relStep});
            p.push_back({Arr, fmt::format("Ea({})", eq), Ea, Ea, relStep * Ea});
        }
        for (auto& name : spNames) {
            size_t k = gas->speciesIndex(name);
            auto td = transportData(k);
            species.push_back(k);
            double eps = pv(td->well_depth), sigma = pv(td->diameter);
            double alpha = pv(td->polarizability);
            // Reference polarizability 1 A^3 if the species has none
            double alphaRef = alpha > 0 ? alpha : 1e-30;
            p.push_back({Trans, fmt::format("eps({})", name), eps, eps, transStep * eps});
            p.push_back({Trans, fmt::format("sigma({})", name), sigma, sigma,
                         transStep * sigma});
            p.push_back({Trans, fmt::format("alpha({})", name), alpha, alphaRef,
                         transStep * alphaRef});
        }
    }

    shared_ptr<GasTransportData> transportData(size_t k) {
        auto td = std::dynamic_pointer_cast<GasTransportData>(
            f.sol->thermo()->species(k)->transport);
        if (!td) {
            throw CanteraError("Params", "No gas transport data for species {}", k);
        }
        return td;
    }

    vector<CanteraDouble> nominal() const {
        vector<CanteraDouble> v;
        for (auto& q : p) {
            v.push_back(q.nominal);
        }
        return v;
    }

    //! Apply the parameter values of the classes in `which` to the flame
    void apply(const vector<CanteraDouble>& v, const vector<Class>& which) {
        auto has = [&](Class c) {
            return std::find(which.begin(), which.end(), c) != which.end();
        };
        auto kin = f.sol->kinetics();
        size_t j = 0;
        for (size_t i = 0; i < kin->nReactions(); i++, j++) {
            if (has(Mult)) {
                kin->setMultiplier(i, v[j]);
            }
        }
        for (size_t i : rxns) {
            if (has(Arr)) {
                // ArrheniusBase(A, b, Ea) keeps its arguments, and the derived m_logA
                // and m_Ea_R, as active values. modifyReaction copies the rate into the
                // MultiRate evaluator and resets its shared rate data.
                auto r0 = kin->reaction(i);
                auto rate = make_shared<ArrheniusRate>(v[j], v[j+1], v[j+2]);
                auto rn = make_shared<Reaction>(r0->reactants, r0->products, rate);
                rn->reversible = r0->reversible;
                rn->duplicate = r0->duplicate;
                kin->modifyReaction(i, rn);
            }
            j += 3;
        }
        if (has(Trans) && !species.empty()) {
            for (size_t k : species) {
                auto td = transportData(k);
                td->well_depth = v[j];
                td->diameter = v[j+1];
                td->polarizability = v[j+2];
                j += 3;
            }
            // Recompute all collision parameters and property fits. Flow1D picks up
            // the new transport object through the Solution's changed callback.
            // (Solution::setTransportModel does nothing if the model is unchanged.)
            f.sol->setTransport(newTransport(f.sol->thermo(), f.transport));
        }
        kin->invalidateCache();
    }

    //! Normalized sensitivity (scale / y) dy/dp
    double normalized(size_t j, double dydp, double y) const {
        return p[j].scale / y * dydp;
    }
};

using Matrix = vector<vector<double>>; // [output][parameter]

//! 4th-order central differences of the outputs with respect to parameters in `idx`
static Matrix finiteDifferences(Params& P, const vector<size_t>& idx, double stepFactor)
{
    Matrix fd(outNames.size(), vector<double>(P.p.size(), 0.0));
    auto v0 = P.nominal();
    for (size_t j : idx) {
        double h = P.p[j].step * stepFactor;
        for (auto [m, c] : vector<pair<double, double>>{
                {1, 2./3}, {-1, -2./3}, {2, -1./12}, {-2, 1./12}}) {
            auto v = v0;
            v[j] += m * h;
            P.apply(v, {P.p[j].cls});
            auto y = P.f.run(6);
            for (size_t o = 0; o < y.size(); o++) {
                fd[o][j] += c * pv(y[o]) / h;
            }
        }
        P.apply(v0, {P.p[j].cls});
    }
    P.f.run(6);
    return fd;
}

//! AD derivatives of the outputs with respect to all parameters
static Matrix adDerivatives(Params& P, double& tRecord, double& tEval, double& tapeMB)
{
    Matrix ad(outNames.size(), vector<double>(P.p.size(), 0.0));
    auto v0 = P.nominal();
    const vector<Params::Class> all{Params::Mult, Params::Arr, Params::Trans};
    tRecord = tEval = tapeMB = 0.0;
#if defined(AD_FORWARD)
    auto t0 = Clock::now();
    for (size_t j = 0; j < P.p.size(); j++) {
        auto v = v0;
        // Seed with the parameter scale (derivative with respect to ln p). With a unit
        // seed, F_p is O(1e21) for the well depth [J], and the Jacobian-vector products
        // in differentiateSolution, (F_x v + F_p) - F_p, lose all precision.
        v[j].setGradient(P.p[j].scale);
        P.apply(v, {P.p[j].cls});
        try {
            auto y = P.f.run(1);
            for (size_t o = 0; o < y.size(); o++) {
                ad[o][j] = y[o].getGradient() / P.p[j].scale;
            }
        } catch (CanteraError& err) {
            printf("  %s: %s\n", P.p[j].name.c_str(), err.getMessage().c_str());
            for (size_t o = 0; o < ad.size(); o++) {
                ad[o][j] = NAN;
            }
        }
        P.apply(v0, {P.p[j].cls});
    }
    tRecord = since(t0);
#elif defined(AD_REVERSE)
    auto& tape = CanteraDouble::getTape();
    tape.reset();
    auto t0 = Clock::now();
    tape.setActive();
    auto v = v0;
    for (auto& x : v) {
        tape.registerInput(x);
    }
    P.apply(v, all);
    auto y = P.f.run(1);
    for (auto& x : y) {
        tape.registerOutput(x);
    }
    tape.setPassive();
    tRecord = since(t0);
    tapeMB = tape.getTapeValues().getUsedMemorySize() / 1e6;
    t0 = Clock::now();
    for (size_t o = 0; o < y.size(); o++) {
        tape.clearAdjoints();
        y[o].setGradient(1.0);
        tape.evaluate(); // one evaluation gives d(y_o)/d(all parameters)
        for (size_t j = 0; j < P.p.size(); j++) {
            ad[o][j] = v[j].getGradient();
        }
    }
    tEval = since(t0);
    P.apply(v0, all); // drop the identifiers of this recording
    tape.reset();
#endif
    return ad;
}

static int validate(Flame& f, const string& out, const string& compare)
{
    const double relStep = 5e-3, transStep = 1e-4;
    vector<string> eqs, sp{"H", "H2"};
    if (getenv("PS_SPECIES")) { // e.g. PS_SPECIES="" for no transport parameters
        sp.clear();
        std::istringstream ss(getenv("PS_SPECIES"));
        for (string s; ss >> s;) {
            sp.push_back(s);
        }
    }
    if (f.c.name == "h2") {
        // Important reactions of H2 oxidation; all are elementary Arrhenius reactions
        eqs = {"H + O2 <=> O + OH", "H2 + OH <=> H + H2O", "H + HO2 <=> 2 OH"};
    } else {
        eqs = {"H + O2 <=> O + OH", "CO + OH <=> CO2 + H"};
    }
    Params P(f, eqs, sp, relStep, transStep);
    auto y0 = f.run(1);
    printf("%s build, %s, %s: %zu points, Su = %.10f m/s, T_mid = %.6f K, %zu parameters\n",
           buildName.c_str(), f.c.mech.c_str(), f.transport.c_str(), f.flow->nPoints(),
           pv(y0[0]), pv(y0[1]), P.p.size());
    fflush(stdout);

    auto t0 = Clock::now();
    vector<size_t> idx(P.p.size());
    std::iota(idx.begin(), idx.end(), 0);
    Matrix fd = finiteDifferences(P, idx, 1.0);
    double tFD = since(t0);
    // A second step size for the transport parameters, to show the effect of the
    // piecewise interpolation of the collision integrals
    vector<size_t> tidx;
    for (size_t j = 0; j < P.p.size(); j++) {
        if (P.p[j].cls == Params::Trans) {
            tidx.push_back(j);
        }
    }
    Matrix fd2 = finiteDifferences(P, tidx, 10.0);

    double tRec, tEval, tapeMB;
    Matrix ad = adDerivatives(P, tRec, tEval, tapeMB);
#if !AD_ENABLED
    ad = fd;
#endif
    // Errors in normalized sensitivities, scaled by the largest normalized
    // sensitivity of the same output within the same class of parameters
    int failures = 0;
    std::map<pair<size_t, int>, double> classMax;
    for (size_t o = 0; o < outNames.size(); o++) {
        for (size_t j = 0; j < P.p.size(); j++) {
            auto key = std::make_pair(o, int(P.p[j].cls));
            classMax[key] = std::max(classMax[key],
                std::abs(P.normalized(j, fd[o][j], pv(y0[o]))));
        }
    }
    const char* clsName[] = {"multiplier", "Arrhenius", "transport"};
    std::map<pair<size_t, int>, double> worst;
    FILE* fo = fopen(out.c_str(), "w");
    for (size_t o = 0; o < outNames.size(); o++) {
        printf("\n  %-46s %20s %20s %10s %9s %9s\n", ("d(" + outNames[o] + ")/dp").c_str(),
               "AD", "FD", "S=p/y*dy/dp", "rel err", "scaled");
        for (size_t j = 0; j < P.p.size(); j++) {
            double y = pv(y0[o]);
            double sAD = P.normalized(j, ad[o][j], y);
            double sFD = P.normalized(j, fd[o][j], y);
            double scaled = std::abs(sAD - sFD) / classMax[{o, int(P.p[j].cls)}];
            double rel = std::abs(ad[o][j] - fd[o][j]) / std::abs(fd[o][j]);
            auto& w = worst[{o, int(P.p[j].cls)}];
            w = std::max(w, scaled);
            bool ok = scaled < 1e-6;
            failures += !ok;
            printf("  %-46s %20.12e %20.12e %10.3e %9.1e %9.1e %s\n", P.p[j].name.c_str(),
                   ad[o][j], fd[o][j], sAD, rel, scaled, ok ? "OK" : "FAIL");
            if (P.p[j].cls == Params::Trans) {
                double s2 = P.normalized(j, fd2[o][j], y);
                printf("  %-46s %20s %20.12e %10.3e %9s %9.1e (FD step x10)\n", "", "",
                       fd2[o][j], s2, "",
                       std::abs(sAD - s2) / classMax[{o, int(P.p[j].cls)}]);
            }
            fprintf(fo, "%zu %zu %.17e %.17e %.17e\n", o, j, ad[o][j], fd[o][j], y);
        }
    }
    fclose(fo);
    printf("\n  Worst scaled error AD vs FD (tolerance 1e-6):\n");
    for (auto& [key, w] : worst) {
        printf("    %-6s %-11s %.1e\n", outNames[key.first].c_str(), clsName[key.second], w);
    }
    if (!compare.empty()) {
        std::ifstream in(compare);
        size_t o, j;
        string sa, sb, sy; // strings, because failed derivatives are written as nan
        double worstFR = 0.0, worstRel = 0.0;
        size_t n = 0, missing = 0;
        while (in >> o >> j >> sa >> sb >> sy) {
            double a = std::strtod(sa.c_str(), nullptr);
            n++;
            if (!std::isfinite(a) || !std::isfinite(ad[o][j])) {
                missing++; // failed linear solve in one of the two runs
                continue;
            }
            double scaled = std::abs(P.normalized(j, ad[o][j] - a, pv(y0[o])))
                / classMax[{o, int(P.p[j].cls)}];
            worstFR = std::max(worstFR, scaled);
            // Relative difference only where the sensitivity is not negligible
            if (std::abs(P.normalized(j, a, pv(y0[o])))
                > 1e-6 * classMax[{o, int(P.p[j].cls)}]) {
                worstRel = std::max(worstRel, std::abs(ad[o][j] - a) / std::abs(a));
            }
        }
        // Derivatives of the converged flame come from linear solves (forward: GMRES for
        // F_x dx = -F_p; reverse: LU of the exact banded F_x for F_x^T w = g) of
        // badly conditioned systems that agree to about 1e-10 relative, also
        // for inputs such as T_inlet (solver_validation). Explicit evaluations agree to
        // 1e-12 or better (gradient_validation), but these cannot.
        bool ok = n == outNames.size() * P.p.size() && missing == 0 && worstFR < 1e-8;
        failures += !ok;
        printf("  Forward vs reverse, %zu derivatives (%zu missing): worst scaled difference "
               "%.1e, worst relative difference %.1e (%s 1e-12; limit of the implicit solve "
               "~1e-10)  %s\n", n, missing, worstFR, worstRel,
               worstFR < 1e-12 ? "below" : "above", ok ? "OK" : "FAIL");
    }
    printf("  FD %.1f s (%zu parameters x 4 evaluations x 6 solves); AD %.2f s",
           tFD, P.p.size(), tRec + tEval);
#if defined(AD_REVERSE)
    printf(" (record %.2f s, 2 evaluations %.3f s, tape %.1f MB, peak RSS %.1f MB)", tRec,
           tEval, tapeMB, peakRssMB());
#endif
    printf("\n%s\n", failures ? "FAILED" : "PASSED");
    return failures ? 1 : 0;
}

// ------------------------------------------------------------------------------------
// Timing

struct Stats
{
    double median, min, max;
};

static Stats stats(vector<double> t)
{
    std::sort(t.begin(), t.end());
    size_t n = t.size();
    double med = n % 2 ? t[n/2] : 0.5 * (t[n/2 - 1] + t[n/2]);
    return {med, t.front(), t.back()};
}

struct Csv
{
    FILE* f;
    string prefix;
    Csv(const string& file, const string& p) : prefix(p) {
        bool exists = std::ifstream(file).good();
        f = fopen(file.c_str(), "a");
        if (!exists) {
            fprintf(f, "case,transport,solver,points,build,task,N,reps,median_s,min_s,"
                       "max_s,extra\n");
        }
    }
    ~Csv() {
        fclose(f);
    }
    void fail(const string& task, size_t N, const string& msg) {
        fprintf(f, "%s,%s,%s,%zu,0,,,,FAILED: %s\n", prefix.c_str(), buildName.c_str(),
                task.c_str(), N, msg.c_str());
        fflush(f);
        printf("  %-24s N=%-4zu FAILED: %s\n", task.c_str(), N, msg.c_str());
    }
    void add(const string& task, size_t N, const vector<double>& t,
             const string& extra="") {
        auto s = stats(t);
        fprintf(f, "%s,%s,%s,%zu,%zu,%.6f,%.6f,%.6f,%s\n", prefix.c_str(),
                buildName.c_str(), task.c_str(), N, t.size(), s.median, s.min, s.max,
                extra.c_str());
        fflush(f);
        printf("  %-24s N=%-4zu reps=%zu  median %9.4f s  [%9.4f, %9.4f]  %s\n",
               task.c_str(), N, t.size(), s.median, s.min, s.max, extra.c_str());
        fflush(stdout);
    }
};

static int timing(const Case& c, const string& solver, const string& transport,
                  const string& state, const string& csvFile, int reps, int repsAll)
{
    Flame f(c, solver, transport, state);
    auto kin = f.sol->kinetics();
    size_t nR = kin->nReactions();
    Csv csv(csvFile, fmt::format("{},{},{},{}", c.name, transport, solver,
                                 f.flow->nPoints()));
    printf("%s build, %s, %s, %s: %zu points, %zu reactions, Su = %.8f\n",
           buildName.c_str(), c.mech.c_str(), transport.c_str(), solver.c_str(),
           f.flow->nPoints(), nR, pv(f.speed()));
    fflush(stdout);
    vector<double> x0;
    for (auto& v : f.sim->state()) {
        x0.push_back(pv(v));
    }
    auto restart = [&]() {
        vector<CanteraDouble> x(x0.begin(), x0.end());
        f.sim->setInitialGuess(x);
    };
    vector<size_t> Ns{1, 3, 10, nR};
    auto repsFor = [&](size_t N) { return N == nR ? repsAll : reps; };

    // Plain solve from the initial guess, with grid refinement (no active inputs)
    {
        vector<double> t;
        size_t np = 0;
        for (int r = 0; r < repsAll; r++) {
            auto t0 = Clock::now();
            Flame g(c, solver, transport);
            t.push_back(since(t0));
            np = g.flow->nPoints();
        }
        csv.add("solve_refine", 0, t, fmt::format("{} points", np));
    }

    // Fixed-grid solves from the converged state after perturbing one multiplier by
    // 1e-3 (the unit of work of finite differences); no active inputs
    auto fdSweep = [&](size_t N, bool central) {
        auto t0 = Clock::now();
        if (!central) {
            restart();
            f.sim->solve(0, false);
        }
        for (size_t j = 0; j < N; j++) {
            for (double s : central ? vector<double>{1, -1} : vector<double>{1}) {
                kin->setMultiplier(j, 1.0 + s * 1e-3);
                restart();
                f.sim->solve(0, false);
            }
            kin->setMultiplier(j, 1.0);
        }
        return since(t0);
    };
    {
        size_t n = std::min<size_t>(10, nR);
        vector<double> t;
        for (int r = 0; r < reps; r++) {
            t.push_back(fdSweep(n, true) / (2 * n));
        }
        csv.add("solve_fixed_grid", 1, t, fmt::format("mean of {} perturbed solves", 2 * n));
    }

#if !AD_ENABLED
    for (size_t N : Ns) {
        vector<double> t1, t2;
        for (int r = 0; r < repsFor(N); r++) {
            t1.push_back(fdSweep(N, false));
            t2.push_back(fdSweep(N, true));
        }
        csv.add("fd_one_sided_N+1", N, t1, fmt::format("{} solves", N + 1));
        csv.add("fd_central_2N", N, t2, fmt::format("{} solves", 2 * N));
    }
#elif defined(AD_FORWARD)
    for (size_t N : Ns) {
        vector<double> t;
        double check = 0.0;
        int failed = 0;
        for (int r = 0; r < repsFor(N); r++) {
            auto t0 = Clock::now();
            for (size_t j = 0; j < N; j++) {
                CanteraDouble m = 1.0;
                m.setGradient(1.0);
                kin->setMultiplier(j, m);
                kin->invalidateCache();
                restart();
                try {
                    f.sim->solve(0, false);
                    check += f.speed().getGradient();
                } catch (CanteraError&) {
                    failed++; // linear solve of differentiateSolution failed
                }
                kin->setMultiplier(j, 1.0);
            }
            t.push_back(since(t0));
        }
        csv.add("forward_directions", N, t,
                fmt::format("{} seeded solves; sum dSu/dk {:.10e}; {} failed solves",
                            N, check / repsFor(N), failed / repsFor(N)));
    }
#else
    auto& tape = CanteraDouble::getTape();
    {
        vector<double> tRec, tEval, tTot;
        double mem = 0, alloc = 0, sum = 0;
        for (int r = 0; r < repsAll; r++) {
            restart();
            tape.reset();
            auto t0 = Clock::now();
            tape.setActive();
            vector<CanteraDouble> m(nR, 1.0);
            for (size_t j = 0; j < nR; j++) {
                tape.registerInput(m[j]);
                kin->setMultiplier(j, m[j]);
            }
            kin->invalidateCache();
            try {
                f.sim->solve(0, false);
            } catch (CanteraError& err) {
                tape.setPassive();
                tape.reset();
                for (size_t j = 0; j < nR; j++) {
                    kin->setMultiplier(j, 1.0);
                }
                csv.fail("reverse_gradient_total", nR, err.getMessage());
                return 0;
            }
            CanteraDouble su = f.speed();
            tape.registerOutput(su);
            tape.setPassive();
            tRec.push_back(since(t0));
            auto values = tape.getTapeValues();
            mem = values.getUsedMemorySize() / 1e6;
            alloc = values.getAllocatedMemorySize() / 1e6;
            auto t1 = Clock::now();
            su.setGradient(1.0);
            try {
                // The linear solve of the implicit function theorem runs here
                tape.evaluate();
            } catch (CanteraError& err) {
                tape.reset();
                for (size_t j = 0; j < nR; j++) {
                    kin->setMultiplier(j, 1.0);
                }
                csv.fail("reverse_gradient_total", nR, err.getMessage());
                return 0;
            }
            sum = 0;
            for (size_t j = 0; j < nR; j++) {
                sum += m[j].getGradient();
            }
            tEval.push_back(since(t1));
            tTot.push_back(since(t0));
            if (r == 0) {
                values.formatDefault(std::cout);
            }
            for (size_t j = 0; j < nR; j++) {
                kin->setMultiplier(j, 1.0);
            }
            tape.reset();
        }
        csv.add("reverse_record", nR, tRec,
                fmt::format("tape used {:.1f} MB allocated {:.1f} MB; process peak RSS "
                            "{:.1f} MB", mem, alloc, peakRssMB()));
        csv.add("reverse_evaluate", nR, tEval, fmt::format("sum dSu/dk {:.10e}", sum));
        csv.add("reverse_gradient_total", nR, tTot, "record + evaluate");
    }
#endif
    return 0;
}

// ------------------------------------------------------------------------------------
// Adjoint sensitivities (normal build)

static int adjoint(Flame& f, const string& adFile, const string& csvFile, int reps)
{
#if AD_ENABLED
    throw NotImplementedError("adjoint", "Run the adjoint check with a normal build");
#else
    auto kin = f.sol->kinetics();
    size_t nR = kin->nReactions();
    size_t n = f.sim->size();
    double Su = f.speed();
    // As FreeFlame.get_flame_speed_reaction_sensitivities and Sim1D.solve_adjoint
    // in the Python interface
    auto sensitivities = [&](double dp) {
        vector<double> dgdx(n, 0.0), L(n), fplus(n), fminus(n), s(nR);
        dgdx[f.speedIndex()] = 1.0;
        f.sim->solveAdjoint(dgdx, L);
        for (size_t i = 0; i < nR; i++) {
            kin->setMultiplier(i, 1.0 + dp);
            f.sim->getResidual(0.0, fplus);
            kin->setMultiplier(i, 1.0 - dp);
            f.sim->getResidual(0.0, fminus);
            kin->setMultiplier(i, 1.0);
            double dot = 0.0;
            for (size_t k = 0; k < n; k++) {
                dot += L[k] * (fplus[k] - fminus[k]) / (2 * dp);
            }
            s[i] = -dot / Su;
        }
        return s;
    };
    vector<double> t;
    vector<double> s;
    for (int r = 0; r < reps; r++) {
        auto t0 = Clock::now();
        s = sensitivities(1e-5);
        t.push_back(since(t0));
    }
    Csv csv(csvFile, fmt::format("{},{},{},{}", f.c.name, f.transport, "banded-direct",
                                 f.flow->nPoints()));
    csv.add("adjoint", nR, t, "1 Jacobian + 1 transposed solve + 2N residuals");

    // AD reference: d(Su)/d(k_i) from `validate`, normalized like Python (1/Su)
    vector<double> ad(nR, NAN);
    std::ifstream in(adFile);
    size_t o, j;
    string sa, sb, sy; // strings, because failed derivatives are written as nan
    while (in >> o >> j >> sa >> sb >> sy) {
        if (o == 0 && j < nR) {
            ad[j] = std::strtod(sa.c_str(), nullptr) / std::strtod(sy.c_str(), nullptr);
        }
    }
    double smax = 0;
    for (double v : ad) {
        smax = std::max(smax, std::abs(v));
    }
    auto report = [&](const vector<double>& sa, const string& label) {
        vector<double> rel, scaled;
        printf("\n  %s\n  %-36s %20s %20s %9s %9s\n", label.c_str(), "reaction",
               "AD (reverse)", "adjoint", "rel diff", "scaled");
        for (size_t i = 0; i < nR; i++) {
            double r = std::abs(sa[i] - ad[i]) / std::abs(ad[i]);
            double sc = std::abs(sa[i] - ad[i]) / smax;
            // Reactions without effect (e.g. third body AR, which is absent) have
            // |S| ~ 1e-60 in AD and 0 in the adjoint; leave them out of the statistics
            if (std::abs(ad[i]) > 1e-10 * smax) {
                rel.push_back(r);
                scaled.push_back(sc);
            }
            printf("  %-36s %20.12e %20.12e %9.1e %9.1e\n",
                   fmt::format("k{}: {}", i, kin->reaction(i)->equation()).c_str(),
                   ad[i], sa[i], r, sc);
        }
        auto sr = stats(rel), ss = stats(scaled);
        printf("  %zu of %zu reactions compared (AD available, |S| > 1e-10 max |S|): relative "
               "difference max %.2e, median %.2e; scaled by max |S|: max %.2e, median %.2e\n",
               rel.size(), nR, sr.max, sr.median, ss.max, ss.median);

        return std::make_pair(sr, ss);
    };
    auto st = report(s, "Default Jacobian (relative perturbation 1e-5), dp = 1e-5");
    // The same with a more accurate finite difference Jacobian, and with a different
    // step for dF/dp, to separate the two sources of error
    f.sim->setJacobianPerturbation(1e-7, 1e-12, 0.0);
    auto st2 = report(sensitivities(1e-5), "Jacobian relative perturbation 1e-7, dp = 1e-5");
    f.sim->setJacobianPerturbation(1e-5, 1e-10, 0.0);
    auto st3 = report(sensitivities(1e-3), "Default Jacobian, dp = 1e-3");
    csv.add("adjoint_vs_AD", nR, {st.first.median},
            fmt::format("median rel diff (time column); max rel {:.2e}; max scaled {:.2e}; "
                        "Jacobian perturbation 1e-7: max rel {:.2e} median {:.2e}; "
                        "dp 1e-3: max rel {:.2e}",
                        st.first.max, st.second.max, st2.first.max, st2.first.median,
                        st3.first.max));
    return 0;
#endif
}

int main(int argc, char** argv)
{
    if (argc < 6) {
        printf("Usage: see the header of parameter_sensitivity.cpp\n");
        return 2;
    }
    string what = argv[1];
    try {
        Case c = getCase(argv[2]);
        string solver = argv[3], transport = argv[4], state = argv[5];
        if (what == "prepare") {
            auto t0 = Clock::now();
            Flame f(c, solver, transport);
            f.save(state);
            printf("%s, %s: %zu points, Su = %.10f m/s, %.1f s\n", c.mech.c_str(),
                   transport.c_str(), f.flow->nPoints(), pv(f.speed()), since(t0));
            return 0;
        } else if (what == "validate" && argc > 6) {
            Flame f(c, solver, transport, state);
            return validate(f, argv[6], argc > 7 ? argv[7] : "");
        } else if (what == "timing" && argc > 7) {
            int reps = std::atoi(argv[7]);
            return timing(c, solver, transport, state, argv[6], reps,
                          argc > 8 ? std::atoi(argv[8]) : reps);
        } else if (what == "adjoint" && argc > 8) {
            Flame f(c, solver, transport, state);
            return adjoint(f, argv[6], argv[7], std::atoi(argv[8]));
        }
    } catch (CanteraError& err) {
        printf("%s\n", err.what());
        return 2;
    }
    printf("Unknown mode or missing arguments\n");
    return 2;
}
