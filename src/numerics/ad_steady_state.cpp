//! @file ad_steady_state.cpp Derivatives of steady-state solutions with AD types

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/numerics/SteadyStateSystem.h"
#include "cantera/numerics/ad_linear_solve.h"
#include <cmath>

#if AD_ENABLED

namespace Cantera
{

#if defined(AD_REVERSE)
namespace {

using Tape = CanteraDouble::Tape;
using Identifier = CanteraDouble::Identifier;
using VectorAccess = codi::VectorAccessInterface<double, Identifier>;

static_assert(Tape::LinearIndexHandling, "Requires a tape with linear index management");

//! Set the adjoints of a recorded residual evaluation from w and evaluate the recording
void applyTranspose(Tape& tape, const Tape::Position& begin, const Tape::Position& end,
                    const vector<Identifier>& res, Identifier first,
                    const vector<double>& w, vector<double>& adj)
{
    std::fill(adj.begin() + first, adj.end(), 0.0);
    for (size_t i = 0; i < w.size(); i++) {
        if (res[i] != 0) {
            adj[res[i]] += w[i];
        }
    }
    tape.evaluate(end, begin, adj.data());
}

struct ResidualRecord
{
    shared_ptr<const PassiveFactors> jacobian; //!< Factors of F_x
    vector<Identifier> out; //!< Converged solution

    bool preaccumulated = false;

    // Without preaccumulation
    Tape::Position begin, end; //!< Recorded residual evaluation
    Identifier first = 0; //!< First identifier of the state used for the recording
    vector<Identifier> res; //!< F

    // With preaccumulation: F_p by sparse columns, one for each element of `p`
    vector<Identifier> p; //!< Active values recorded before that F depends on
    vector<size_t> colStart; //!< Column j: elements colStart[j] to colStart[j+1] - 1
    vector<size_t> rows;
    vector<double> values;

    static void reverse(Tape* tape, void* d, VectorAccess* access) {
        const auto& rec = *static_cast<const ResidualRecord*>(d);
        size_t n = rec.out.size();
        vector<double> adj;
        if (!rec.preaccumulated) {
            adj.resize(rec.out[0], 0.0);
        }
        for (size_t dim = 0; dim < access->getVectorSize(); dim++) {
            vector<double> w(n);
            for (size_t i = 0; i < n; i++) {
                w[i] = access->getAdjoint(rec.out[i], dim);
                access->resetAdjoint(rec.out[i], dim);
            }
            rec.jacobian->solveTranspose(w);
            if (rec.preaccumulated) {
                for (size_t j = 0; j < rec.p.size(); j++) {
                    double sum = 0.0;
                    for (size_t k = rec.colStart[j]; k < rec.colStart[j+1]; k++) {
                        sum += rec.values[k] * w[rec.rows[k]];
                    }
                    if (sum != 0.0) {
                        access->updateAdjoint(rec.p[j], dim, -sum);
                    }
                }
            } else {
                applyTranspose(*tape, rec.begin, rec.end, rec.res, 0, w, adj);
                for (Identifier id = 1; id < rec.first; id++) {
                    if (adj[id] != 0.0) {
                        access->updateAdjoint(id, dim, -adj[id]);
                    }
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

#if defined(AD_FORWARD)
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
    auto product = [&](const vector<double>& v) { // F_x v
        for (size_t i = 0; i < n; i++) {
            xin[i].setGradient(v[i]);
        }
        vector<double> y = tangent();
        for (size_t i = 0; i < n; i++) {
            y[i] -= dF0[i];
        }
        return y;
    };
    // Solve F_x dx = -F_p dp, preconditioned with P
    auto solve = [&](const PassiveFactors& P, bool* converged, double required) {
        auto apply = [&](const vector<double>& v) {
            vector<double> y = product(v);
            P.solve(y);
            return y;
        };
        vector<double> b(n);
        for (size_t i = 0; i < n; i++) {
            b[i] = -dF0[i];
        }
        P.solve(b);
        return adGmres(apply, b, converged, required);
    };
    bool converged;
    vector<double> dx = solve(*factorize(), &converged, 1e-8);
    if (!converged) {
        dx = solve(*adBandFactors(n, bandwidth(), product, false), nullptr, 1e-6);
    }
    for (size_t i = 0; i < n; i++) {
        x[i].setGradient(dx[i]);
    }
#else
    auto& tape = CanteraDouble::getTape();
    if (!tape.isActive()) {
        return;
    }
    auto rec = make_unique<ResidualRecord>();
    vector<Identifier> in(n);
    for (size_t i = 0; i < n; i++) {
        tape.registerInput(xin[i]);
        in[i] = xin[i].getIdentifier();
    }
    Identifier first = in[0];
    Tape::Position begin = tape.getPosition();
    eval(xin, res, 0.0, 0);
    Tape::Position end = tape.getPosition();
    vector<Identifier> resId(n);
    for (size_t i = 0; i < n; i++) {
        resId[i] = res[i].getIdentifier();
    }

    // Evaluate the recording with custom adjoint vectors
    tape.setPassive();
    vector<double> adj(tape.getIndexManager().getLargestCreatedIndex() + 1, 0.0);

    // Exact F_x from 2 bw + 1 reverse evaluations
    auto product = [&](const vector<double>& w) { // F_x^T w
        applyTranspose(tape, begin, end, resId, first, w, adj);
        vector<double> y(n);
        for (size_t i = 0; i < n; i++) {
            y[i] = adj[in[i]];
        }
        return y;
    };
    rec->jacobian = adBandFactors(n, bandwidth(), product, true);

    if (m_ad_preaccumulate) {
        vector<double> w(n);
        for (size_t i = 0; i < n; i++) {
            // Distinct weights in [1, 2) (golden-ratio sequence) so no parameter's
            // entries cancel across rows, e.g. by mass conservation, and get dropped
            w[i] = 1.0 + std::fmod(0.6180339887498949 * i, 1.0);
        }
        std::fill(adj.begin(), adj.end(), 0.0);
        applyTranspose(tape, begin, end, resId, 0, w, adj);
        for (Identifier id = 1; id < first; id++) {
            if (adj[id] != 0.0) {
                rec->p.push_back(id);
            }
        }
        // F_p by columns, from one forward evaluation for each of these values.
        std::fill(adj.begin(), adj.end(), 0.0);
        rec->colStart.push_back(0);
        for (Identifier id : rec->p) {
            adj[id] = 1.0;
            tape.evaluateForward(begin, end, adj.data());
            for (size_t i = 0; i < n; i++) {
                double v = (resId[i] != 0) ? adj[resId[i]] : 0.0;
                if (v != 0.0) {
                    rec->rows.push_back(i);
                    rec->values.push_back(v);
                }
            }
            adj[id] = 0.0;
            rec->colStart.push_back(rec->rows.size());
        }
        rec->preaccumulated = true;
        tape.resetTo(begin);
        vector<CanteraDouble> xp(n);
        for (size_t i = 0; i < n; i++) {
            xp[i] = castToPassiveDouble(xin[i]);
        }
        eval(xp, res, 0.0, 0);
    } else {
        rec->begin = begin;
        rec->end = end;
        rec->first = first;
        rec->res = std::move(resId);
    }
    tape.setActive();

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
