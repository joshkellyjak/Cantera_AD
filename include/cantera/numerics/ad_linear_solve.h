//! @file ad_linear_solve.h Linear solves with AD types
//!
//! For internal use in AD builds only.

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#ifndef CT_AD_LINEAR_SOLVE_H
#define CT_AD_LINEAR_SOLVE_H

#include "cantera/base/ct_defs.h"
#include "cantera/base/ct_ad_functionality.h"

#if AD_ENABLED

namespace Cantera
{

//! Factors of a matrix A with plain double elements. Factors are shared with the tape in
//! reverse mode, so they must not be modified after they are used in adLinearSolve().
class PassiveFactors
{
public:
    virtual ~PassiveFactors() = default;
    //! Solve A x = b in place
    virtual void solve(vector<double>& b) const = 0;
    //! Solve A^T x = b in place
    virtual void solveTranspose(vector<double>& b) const = 0;
};

//! Elements of a matrix with their positions
struct ADMatrixElements
{
    vector<size_t> rows;
    vector<size_t> cols;
    vector<const CanteraDouble*> values;

    void add(size_t row, size_t col, const CanteraDouble& value) {
        rows.push_back(row);
        cols.push_back(col);
        values.push_back(&value);
    }
};

//! Whether the derivative information of `value` affects an ongoing computation
inline bool adIsActive(const CanteraDouble& value)
{
#if defined(AD_FORWARD)
    return value.getGradient() != 0.0;
#else
    auto& tape = CanteraDouble::getTape();
    return tape.isActive() && tape.isIdentifierActive(value.getIdentifier());
#endif
}

//! Stop recording in reverse mode until the object is destroyed or restore() is called.
//! Has no effect in forward mode, or if the tape is not recording.
class ADPassiveScope
{
public:
#if defined(AD_REVERSE)
    ADPassiveScope() : m_active(CanteraDouble::getTape().isActive()) {
        CanteraDouble::getTape().setPassive();
    }
    void restore() {
        if (m_active) {
            CanteraDouble::getTape().setActive();
        }
        m_active = false;
    }
private:
    bool m_active;
#else
    ADPassiveScope() {}
    void restore() {}
#endif
public:
    ~ADPassiveScope() {
        restore();
    }
    ADPassiveScope(const ADPassiveScope&) = delete;
    ADPassiveScope& operator=(const ADPassiveScope&) = delete;
};

//! Solve A x = b for plain doubles with GMRES.
//! @param apply  Function calculating the (preconditioned) product A v
//! @param b  (Preconditioned) right-hand side
//! @param[out] converged  If given, set to whether the relative residual is below
//!     `required`, instead of throwing an exception if it isn't.
//! @param required  Largest acceptable relative residual
//! @throws CanteraError if the relative residual can't be reduced below `required` and
//!     `converged` is not given
vector<double> adGmres(const function<vector<double>(const vector<double>&)>& apply,
                       const vector<double>& b, bool* converged=nullptr,
                       double required=1e-8);

//! Factors of a band matrix A with plain double elements, assembled from 2 bw + 1
//! products of A or A^T with seed vectors (each sums the columns or rows whose
//! indices are equal modulo 2 bw + 1, which don't share a row or column in the band).
//! @param n  Size of A
//! @param bw  Lower and upper bandwidth of A
//! @param product  Function calculating A v, or A^T v if `transposed` is true
//! @param transposed  Whether `product` calculates A^T v
shared_ptr<const PassiveFactors> adBandFactors(
    size_t n, size_t bw, const function<vector<double>(const vector<double>&)>& product,
    bool transposed);

//! Solve A x = b, differentiating the solution instead of the solver.
//!
//! The values are computed with the passive factors of A. In forward mode, the tangents
//! are the solution of A dx = db - dA x. In reverse mode, the solve is recorded as an
//! external function, whose reverse evaluation is A^T w = x_bar; b_bar += w;
//! A_bar(i,j) -= w(i) x(j).
//!
//! @param factors  Factors of A
//! @param active  Elements of A for which adIsActive() is true
//! @param b  Right-hand side
//! @param[out] x  Solution. Can be the same memory as `b`.
void adLinearSolve(shared_ptr<const PassiveFactors> factors,
                   const ADMatrixElements& active,
                   span<const CanteraDouble> b, span<CanteraDouble> x);

}

#endif
#endif
