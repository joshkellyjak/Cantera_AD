//! @file ad_linear_solve.cpp Linear solves with AD types

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/numerics/ad_linear_solve.h"

#if AD_ENABLED

#include "cantera/base/ctexceptions.h"
#include "cantera/numerics/BandMatrix.h"
#include <cmath>

namespace Cantera
{

#if defined(AD_REVERSE)
namespace {

//! Data needed for the reverse evaluation
struct SolveData
{
    shared_ptr<const PassiveFactors> factors;
    vector<size_t> rows; //!< rows of the active matrix elements
    vector<size_t> cols; //!< columns of the active matrix elements
};

//! Inputs are b, followed by the active matrix elements. The output is x.
void reverseSolve(const double* in, double* in_b, size_t nIn, const double* x,
                  const double* x_b, size_t n, codi::ExternalFunctionUserData* d)
{
    const auto& data = *d->getDataByIndex<shared_ptr<const SolveData>>(0);
    vector<double> w(x_b, x_b + n);
    data.factors->solveTranspose(w);
    std::copy(w.begin(), w.end(), in_b);
    for (size_t k = 0; k < data.rows.size(); k++) {
        in_b[n + k] = -w[data.rows[k]] * x[data.cols[k]];
    }
}

}
#endif

vector<double> adGmres(const function<vector<double>(const vector<double>&)>& apply,
                       const vector<double>& b, bool* converged, double required)
{
    const size_t maxIter = std::min<size_t>(200, b.size());
    const double target = 1e-13; // aim for roundoff
    size_t n = b.size();
    auto dot = [n](const vector<double>& u, const vector<double>& v) {
        double sum = 0.0;
        for (size_t i = 0; i < n; i++) {
            sum += u[i] * v[i];
        }
        return sum;
    };
    vector<double> x(n, 0.0), r(b);
    double bnorm = std::sqrt(dot(b, b));
    if (converged) {
        *converged = true;
    }
    if (bnorm == 0.0) {
        return x;
    }
    if (!std::isfinite(bnorm)) {
        throw CanteraError("adGmres", "Right-hand side is not finite.");
    }
    double rel = 1.0;
    // A second cycle removes the roundoff error of the first one
    for (int cycle = 0; cycle < 3 && rel > target; cycle++) {
        double beta = std::sqrt(dot(r, r));
        vector<vector<double>> V, H; // H is stored by columns
        vector<double> cs, sn, g{beta};
        V.push_back(r);
        for (auto& v : V[0]) {
            v /= beta;
        }
        for (size_t k = 0; k < maxIter; k++) {
            vector<double> w = apply(V[k]);
            vector<double> h(k + 2, 0.0);
            for (int pass = 0; pass < 2; pass++) { // with reorthogonalization
                for (size_t j = 0; j <= k; j++) {
                    double p = dot(w, V[j]);
                    h[j] += p;
                    for (size_t i = 0; i < n; i++) {
                        w[i] -= p * V[j][i];
                    }
                }
            }
            h[k+1] = std::sqrt(dot(w, w));
            double hnext = h[k+1];
            for (size_t j = 0; j < k; j++) {
                double t = cs[j] * h[j] + sn[j] * h[j+1];
                h[j+1] = -sn[j] * h[j] + cs[j] * h[j+1];
                h[j] = t;
            }
            double d = std::hypot(h[k], h[k+1]);
            if (d == 0.0 || !std::isfinite(d)) {
                break;
            }
            cs.push_back(h[k] / d);
            sn.push_back(h[k+1] / d);
            h[k] = d;
            g.push_back(-sn[k] * g[k]);
            g[k] *= cs[k];
            H.push_back(h);
            if (std::abs(g[k+1]) < target * bnorm || hnext < 1e-15 * d) {
                break;
            }
            for (auto& v : w) {
                v /= hnext;
            }
            V.push_back(std::move(w));
        }
        vector<double> y(H.size());
        for (size_t j = H.size(); j-- > 0;) {
            y[j] = g[j];
            for (size_t k = j + 1; k < H.size(); k++) {
                y[j] -= H[k][j] * y[k];
            }
            y[j] /= H[j][j];
        }
        vector<double> xnew(x);
        for (size_t j = 0; j < y.size(); j++) {
            for (size_t i = 0; i < n; i++) {
                xnew[i] += y[j] * V[j][i];
            }
        }
        vector<double> Ax = apply(xnew);
        vector<double> rnew(n);
        for (size_t i = 0; i < n; i++) {
            rnew[i] = b[i] - Ax[i];
        }
        double relnew = std::sqrt(dot(rnew, rnew)) / bnorm;
        if (!(relnew < rel)) {
            break; // no further improvement
        }
        rel = relnew;
        x = xnew;
        r = rnew;
    }
    if (rel > required) {
        if (converged) {
            *converged = false;
        } else {
            throw CanteraError("adGmres", "Solution of the linear system for "
                "derivatives did not converge: relative residual is {:.2e}.", rel);
        }
    }
    return x;
}

shared_ptr<const PassiveFactors> adBandFactors(
    size_t n, size_t bw, const function<vector<double>(const vector<double>&)>& product,
    bool transposed)
{
    ADPassiveScope passive;
    size_t nc = std::min(n, 2 * bw + 1);
    BandMatrix A(n, bw, bw);
    vector<double> seed(n);
    for (size_t c = 0; c < nc; c++) {
        for (size_t k = 0; k < n; k++) {
            seed[k] = (k % nc == c) ? 1.0 : 0.0;
        }
        vector<double> y = product(seed);
        for (size_t i = 0; i < n; i++) {
            // The seeded index within the band around i
            size_t lo = (i > bw) ? i - bw : 0;
            size_t k = lo + (c + nc - lo % nc) % nc;
            if (k >= n || k > i + bw) {
                continue;
            }
            if (transposed) {
                A(k, i) = y[i];
            } else {
                A(i, k) = y[i];
            }
        }
    }
    A.factor();
    return A.passiveFactors();
}

void adLinearSolve(shared_ptr<const PassiveFactors> factors,
                   const ADMatrixElements& active,
                   span<const CanteraDouble> b, span<CanteraDouble> x)
{
    size_t n = b.size();
    vector<double> xp(n);
    for (size_t i = 0; i < n; i++) {
        xp[i] = castToPassiveDouble(b[i]);
    }
    factors->solve(xp);

#if defined(AD_FORWARD)
    vector<double> dx(n);
    bool any = !active.values.empty();
    for (size_t i = 0; i < n; i++) {
        dx[i] = b[i].getGradient();
        any = any || dx[i] != 0.0;
    }
    if (any) {
        for (size_t k = 0; k < active.values.size(); k++) {
            dx[active.rows[k]] -= active.values[k]->getGradient() * xp[active.cols[k]];
        }
        factors->solve(dx);
    }
    for (size_t i = 0; i < n; i++) {
        x[i] = xp[i];
        x[i].setGradient(dx[i]);
    }
#else
    bool any = !active.values.empty();
    for (size_t i = 0; i < n && !any; i++) {
        any = adIsActive(b[i]);
    }
    auto setValues = [&]() {
        for (size_t i = 0; i < n; i++) {
            x[i] = xp[i];
        }
    };
    if (!any) {
        setValues();
        return;
    }
    codi::ExternalFunctionHelper<CanteraDouble> helper(true);
    helper.disableInputPrimalStore();
    for (size_t i = 0; i < n; i++) {
        helper.addInput(b[i]);
    }
    for (const auto* value : active.values) {
        helper.addInput(*value);
    }
    for (size_t i = 0; i < n; i++) {
        helper.addOutput(x[i]);
    }
    helper.callPrimalFuncWithADType(setValues);
    auto data = make_shared<const SolveData>(
        SolveData{factors, active.rows, active.cols});
    helper.addUserData(data);
    helper.addToTape(reverseSolve);
#endif
}

}

#endif
