//! @file ad_steady_state.cpp Derivatives of steady-state solutions with AD types

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/numerics/SteadyStateSystem.h"
#include "cantera/numerics/ad_linear_solve.h"

#if AD_ENABLED

namespace Cantera
{

#if defined(AD_REVERSE)
namespace {

using Tape = CanteraDouble::Tape;
using Identifier = CanteraDouble::Identifier;
using VectorAccess = codi::VectorAccessInterface<double, Identifier>;

//! Recording of one residual evaluation F(x, p)
struct ResidualRecord
{
    shared_ptr<const PassiveFactors> factors; //!< Approximation of F_x
    Tape::Position begin, end;
    vector<Identifier> in; //!< x, as used in the recorded evaluation
    vector<Identifier> res; //!< F
    vector<Identifier> out; //!< Converged solution

    //! Set x_bar = F_x^T w, p_bar = F_p^T w
    void applyTranspose(Tape* tape, const vector<double>& w, vector<double>& adj) const {
        std::fill(adj.begin(), adj.end(), 0.0);
        for (size_t i = 0; i < w.size(); i++) {
            if (res[i] != 0) {
                adj[res[i]] += w[i];
            }
        }
        tape->evaluate(end, begin, adj.data());
    }

    static void reverse(Tape* tape, void* d, VectorAccess* access) {
        const auto& rec = *static_cast<const ResidualRecord*>(d);
        size_t n = rec.in.size();
        // All identifiers used in the recorded evaluation are smaller than those of the
        // solution, and those of p are smaller than those of x. This is guaranteed by
        // the linear index management of codi::RealReverse.
        static_assert(Tape::LinearIndexHandling,
                      "Requires a tape with linear index management");
        vector<double> adj(rec.out[0], 0.0);
        auto apply = [&](const vector<double>& w) {
            rec.applyTranspose(tape, w, adj);
            vector<double> y(n);
            for (size_t i = 0; i < n; i++) {
                y[i] = adj[rec.in[i]];
            }
            rec.factors->solveTranspose(y);
            return y;
        };
        for (size_t dim = 0; dim < access->getVectorSize(); dim++) {
            vector<double> xbar(n);
            for (size_t i = 0; i < n; i++) {
                xbar[i] = access->getAdjoint(rec.out[i], dim);
                access->resetAdjoint(rec.out[i], dim);
            }
            rec.factors->solveTranspose(xbar);
            vector<double> w = adGmres(apply, xbar);
            rec.applyTranspose(tape, w, adj);
            for (Identifier id = 1; id < rec.in[0]; id++) {
                if (adj[id] != 0.0) {
                    access->updateAdjoint(id, dim, -adj[id]);
                }
            }
        }
    }

    static void destroy(Tape*, void* d) {
        delete static_cast<ResidualRecord*>(d);
    }
};

}
#endif

void SteadyStateSystem::differentiateSolution()
{
    size_t n = size();
    vector<CanteraDouble>& x = *m_state;
    vector<CanteraDouble> xin(n), res(n);
    for (size_t i = 0; i < n; i++) {
        xin[i] = castToPassiveDouble(x[i]);
    }

    auto factorize = [&]() {
        ADPassiveScope passive;
        setSteadyMode();
        vector<CanteraDouble> xp(n);
        for (size_t i = 0; i < n; i++) {
            xp[i] = castToPassiveDouble(xin[i]);
        }
        evalSSJacobian(xp);
        factorizeJacobian();
        // This Jacobian is not the one that the solver would use
        m_jac_ok = false;
        return m_jac->passiveFactors();
    };

#if defined(AD_FORWARD)
    for (size_t i = 0; i < n; i++) {
        x[i] = xin[i];
    }
    auto tangent = [&]() {
        eval(xin, res, 0.0, 0);
        vector<double> dF(n);
        for (size_t i = 0; i < n; i++) {
            dF[i] = res[i].getGradient();
        }
        return dF;
    };
    const vector<double> dF0 = tangent(); // F_p dp
    if (std::all_of(dF0.begin(), dF0.end(), [](double v) { return v == 0.0; })) {
        return;
    }
    auto factors = factorize();
    auto apply = [&](const vector<double>& v) {
        for (size_t i = 0; i < n; i++) {
            xin[i].setGradient(v[i]);
        }
        vector<double> y = tangent();
        for (size_t i = 0; i < n; i++) {
            y[i] -= dF0[i];
        }
        factors->solve(y);
        return y;
    };
    vector<double> b(n);
    for (size_t i = 0; i < n; i++) {
        b[i] = -dF0[i];
    }
    factors->solve(b);
    vector<double> dx = adGmres(apply, b);
    for (size_t i = 0; i < n; i++) {
        x[i].setGradient(dx[i]);
    }
#else
    auto& tape = CanteraDouble::getTape();
    if (!tape.isActive()) {
        return;
    }
    auto rec = make_unique<ResidualRecord>();
    rec->factors = factorize();
    for (size_t i = 0; i < n; i++) {
        tape.registerInput(xin[i]);
        rec->in.push_back(xin[i].getIdentifier());
    }
    rec->begin = tape.getPosition();
    eval(xin, res, 0.0, 0);
    rec->end = tape.getPosition();
    for (size_t i = 0; i < n; i++) {
        rec->res.push_back(res[i].getIdentifier());
    }
    for (size_t i = 0; i < n; i++) {
        x[i] = castToPassiveDouble(xin[i]);
        tape.registerExternalFunctionOutput(x[i]);
        rec->out.push_back(x[i].getIdentifier());
    }
    tape.pushExternalFunction(codi::ExternalFunction<Tape>::create(
        ResidualRecord::reverse, rec.release(), ResidualRecord::destroy));
#endif
}

}

#endif
