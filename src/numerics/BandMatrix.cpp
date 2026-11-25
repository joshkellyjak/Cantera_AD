//! @file BandMatrix.cpp Banded matrices.

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/numerics/BandMatrix.h"
#include "cantera/base/utilities.h"
#include "cantera/base/stringUtils.h"
#include "cantera/numerics/ad_linear_solve.h"

#if CT_USE_LAPACK
    #include "cantera/numerics/ctlapack.h"
#else
    #include "sunlinsol/sunlinsol_band.h"
#endif

#include <cstring>
#include <fstream>

using namespace std;

namespace Cantera
{

#if AD_ENABLED && !CT_USE_LAPACK
namespace {

//! LU factors of a band matrix with plain double elements, calculated by SUNDIALS
class PassiveBandLU : public PassiveFactors
{
public:
    vector<double> lu; //!< same layout as BandMatrix::data
    vector<double*> cols; //!< pointers to the columns of #lu
    vector<sunindextype> pivots;
    sunindextype n, nl, smu;

    PassiveBandLU(const vector<CanteraDouble>& data, size_t n_, size_t kl, size_t ku)
        : lu(castToPassiveDoubleVector(data)), cols(n_), pivots(n_),
          n(static_cast<sunindextype>(n_)), nl(static_cast<sunindextype>(kl)),
          smu(static_cast<sunindextype>(kl + ku))
    {
        for (size_t j = 0; j < n_; j++) {
            cols[j] = &lu[(2*kl + ku + 1) * j];
        }
    }

    int factor() {
        return static_cast<int>(SUNDlsMat_bandGBTRF(cols.data(), n, smu - nl, nl, smu,
                                                    pivots.data()));
    }

    void solve(vector<double>& b) const override {
        // SUNDIALS does not modify the factors
        SUNDlsMat_bandGBTRS(const_cast<double**>(cols.data()), n, smu, nl,
                            const_cast<sunindextype*>(pivots.data()), b.data());
    }

    void solveTranspose(vector<double>& b) const override {
        // Transposed operations of SUNDlsMat_bandGBTRS, in reverse order
        for (sunindextype k = 0; k < n; k++) {
            const double* diag = cols[k] + smu;
            for (sunindextype i = std::max<sunindextype>(0, k - smu); i < k; i++) {
                b[k] -= diag[i - k] * b[i];
            }
            b[k] /= diag[0];
        }
        for (sunindextype k = n - 2; k >= 0; k--) {
            const double* diag = cols[k] + smu;
            sunindextype last = std::min(n - 1, k + nl);
            for (sunindextype i = k + 1; i <= last; i++) {
                b[k] += diag[i - k] * b[i];
            }
            std::swap(b[k], b[pivots[k]]);
        }
    }
};

}
#endif

// pImpl wrapper class for vector of Sundials index types to avoid needing to
// include Sundials headers in BandMatrix.h
struct BandMatrix::PivData {
#if CT_USE_LAPACK
    vector<int> data;
#else
    vector<sunindextype> data;
#endif
#if AD_ENABLED && !CT_USE_LAPACK
    //! LU factors of the matrix elements as plain doubles
    shared_ptr<const PassiveFactors> factors;
#endif
};

BandMatrix::BandMatrix() :
    m_ipiv{new PivData()}
{
}

BandMatrix::~BandMatrix()
{
    // Needs to be defined here so m_ipiv can be deleted
}

BandMatrix::BandMatrix(size_t n, size_t kl, size_t ku, CanteraDouble v)   :
    m_n(n),
    m_kl(kl),
    m_ku(ku),
    m_ipiv{new PivData()}
{
    data.resize(n*(2*kl + ku + 1));
    ludata.resize(n*(2*kl + ku + 1));
    fill(data.begin(), data.end(), v);
    fill(ludata.begin(), ludata.end(), 0.0);
    m_ipiv->data.resize(m_n);
    m_lu_col_ptrs.resize(n);
    size_t ldab = (2*kl + ku + 1);
    for (size_t j = 0; j < n; j++) {
        m_lu_col_ptrs[j] = &ludata[ldab * j];
    }
}

BandMatrix::BandMatrix(const BandMatrix& y) :
    GeneralMatrix(y),
    data(y.data),
    ludata(y.ludata),
    m_n(y.m_n),
    m_kl(y.m_kl),
    m_ku(y.m_ku),
    m_ipiv{new PivData()},
    m_info(y.m_info)
{
    m_ipiv->data = y.m_ipiv->data;
#if AD_ENABLED && !CT_USE_LAPACK
    m_ipiv->factors = y.m_ipiv->factors;
#endif
    m_lu_col_ptrs.resize(m_n);
    size_t ldab = (2*m_kl + m_ku + 1);
    for (size_t j = 0; j < m_n; j++) {
        m_lu_col_ptrs[j] = &ludata[ldab * j];
    }
}

BandMatrix& BandMatrix::operator=(const BandMatrix& y)
{
    if (&y == this) {
        return *this;
    }
    GeneralMatrix::operator=(y);
    m_n = y.m_n;
    m_kl = y.m_kl;
    m_ku = y.m_ku;
    m_ipiv->data = y.m_ipiv->data;
#if AD_ENABLED && !CT_USE_LAPACK
    m_ipiv->factors = y.m_ipiv->factors;
#endif
    data = y.data;
    ludata = y.ludata;
    m_lu_col_ptrs.resize(m_n);
    size_t ldab = (2*m_kl + m_ku + 1);
    for (size_t j = 0; j < m_n; j++) {
        m_lu_col_ptrs[j] = &ludata[ldab * j];
    }
    m_info = y.m_info;
    return *this;
}

void BandMatrix::resize(size_t n, size_t kl, size_t ku, CanteraDouble v)
{
    m_n = n;
    m_kl = kl;
    m_ku = ku;
    data.resize(n*(2*kl + ku + 1));
    ludata.resize(n*(2*kl + ku + 1));
    m_lu_col_ptrs.resize(m_n);
    size_t ldab = (2*m_kl + m_ku + 1);
    for (size_t j = 0; j < m_n; j++) {
        m_lu_col_ptrs[j] = &ludata[ldab * j];
    }
    m_ipiv->data.resize(m_n);
    fill(data.begin(), data.end(), v);
    m_factored = false;
}

void BandMatrix::bfill(CanteraDouble v)
{
    std::fill(data.begin(), data.end(), v);
    m_factored = false;
}

void BandMatrix::zero()
{
    std::fill(data.begin(), data.end(), 0.0);
    m_factored = false;
}

CanteraDouble& BandMatrix::operator()(size_t i, size_t j)
{
    return value(i,j);
}

CanteraDouble BandMatrix::operator()(size_t i, size_t j) const
{
    return value(i,j);
}

CanteraDouble& BandMatrix::value(size_t i, size_t j)
{
    m_factored = false;
    if (i + m_ku < j || i > j + m_kl) {
        return m_zero;
    }
    return data[index(i,j)];
}

CanteraDouble BandMatrix::value(size_t i, size_t j) const
{
    if (i + m_ku < j || i > j + m_kl) {
        return 0.0;
    }
    return data[index(i,j)];
}

size_t BandMatrix::index(size_t i, size_t j) const
{
    return (2*m_kl + m_ku)*j + m_kl + m_ku + i;
}

CanteraDouble BandMatrix::_value(size_t i, size_t j) const
{
    return data[index(i,j)];
}

size_t BandMatrix::nRows() const
{
    return m_n;
}

size_t BandMatrix::nColumns() const
{
    return m_n;
}

size_t BandMatrix::nSubDiagonals() const
{
    return m_kl;
}

size_t BandMatrix::nSuperDiagonals() const
{
    return m_ku;
}

size_t BandMatrix::ldim() const
{
    return 2*m_kl + m_ku + 1;
}

void BandMatrix::mult(span<const CanteraDouble> b, span<CanteraDouble> prod) const
{
    checkArraySize("BandMatrix::mult", b.size(), m_n);
    checkArraySize("BandMatrix::mult", prod.size(), m_n);
    for (size_t m = 0; m < m_n; m++) {
        CanteraDouble sum = 0.0;
        size_t start = (m >= m_kl) ? m - m_kl : 0;
        size_t stop = std::min(m + m_ku + 1, m_n);
        for (size_t j = start; j < stop; j++) {
            sum += _value(m,j) * b[j];
        }
        prod[m] = sum;
    }
}

void BandMatrix::leftMult(span<const CanteraDouble> b, span<CanteraDouble> prod) const
{
    checkArraySize("BandMatrix::leftMult", b.size(), m_n);
    checkArraySize("BandMatrix::leftMult", prod.size(), m_n);
    for (size_t n = 0; n < m_n; n++) {
        CanteraDouble sum = 0.0;
        size_t start = (n >= m_ku) ? n - m_ku : 0;
        size_t stop = std::min(n + m_kl + 1, m_n);
        for (size_t i = start; i < stop; i++) {
            sum += _value(i,n) * b[i];
        }
        prod[n] = sum;
    }
}

void BandMatrix::factor()
{
#if CT_USE_LAPACK || !AD_ENABLED
    ludata = data;
#endif
#if CT_USE_LAPACK
    ct_dgbtrf(nRows(), nColumns(), nSubDiagonals(), nSuperDiagonals(),
              ludata.data(), ldim(), m_ipiv->data.data(), m_info);
#elif AD_ENABLED
    // AD: The factors are only needed as plain doubles. Derivatives with respect to the
    // matrix elements are accounted for in solve(), using the elements in 'data'.
    auto factors = make_shared<PassiveBandLU>(data, m_n, m_kl, m_ku);
    m_info = factors->factor();
    m_ipiv->factors = factors;
#else
    long int nu = static_cast<long int>(nSuperDiagonals());
    long int nl = static_cast<long int>(nSubDiagonals());
    long int smu = nu + nl;
    m_info = SUNDlsMat_bandGBTRF(m_lu_col_ptrs.data(),
                                 static_cast<long int>(nColumns()),
                                 nu, nl, smu, m_ipiv->data.data());
#endif
    if (m_info != 0) {
        throw Cantera::CanteraError("BandMatrix::factor",
            "Factorization failed with DGBTRF error code {}.", m_info);
    }
    m_factored = true;
}

#if AD_ENABLED
shared_ptr<const PassiveFactors> BandMatrix::passiveFactors() const
{
#if CT_USE_LAPACK
    throw NotImplementedError("BandMatrix::passiveFactors");
#else
    return m_factored ? m_ipiv->factors : nullptr;
#endif
}
#endif

void BandMatrix::solve(span<const CanteraDouble> b, span<CanteraDouble> x)
{
    checkArraySize("BandMatrix::solve", b.size(), m_n);
    checkArraySize("BandMatrix::solve", x.size(), m_n);
    copy(b.begin(), b.begin() + m_n, x.begin());
    solve(x);
}

void BandMatrix::solve(span<CanteraDouble> b, size_t nrhs, size_t ldb)
{
    if (!m_factored) {
        factor();
    }
    if (ldb == 0) {
        ldb = nColumns();
    }
    checkArraySize("BandMatrix::solve", b.size(), nrhs * ldb);
#if CT_USE_LAPACK
    ct_dgbtrs(ctlapack::NoTranspose, nColumns(), nSubDiagonals(),
              nSuperDiagonals(), nrhs, ludata.data(), ldim(),
              m_ipiv->data.data(), b.data(), ldb, m_info);
    if (m_info != 0) {
        throw Cantera::CanteraError("BandMatrix::solve",
            "Linear solve failed with DGBTRS error code {}.", m_info);
    }
#elif AD_ENABLED
    ADMatrixElements active;
    for (size_t j = 0; j < m_n; j++) {
        size_t stop = std::min(j + m_kl + 1, m_n);
        for (size_t i = (j > m_ku) ? j - m_ku : 0; i < stop; i++) {
            if (adIsActive(data[index(i,j)])) {
                active.add(i, j, data[index(i,j)]);
            }
        }
    }
    for (size_t n = 0; n < nrhs; n++) {
        auto bn = b.subspan(n * ldb, m_n);
        adLinearSolve(m_ipiv->factors, active, bn, bn);
    }
    m_info = 0;
#else
    long int nu = static_cast<long int>(nSuperDiagonals());
    long int nl = static_cast<long int>(nSubDiagonals());
    long int smu = nu + nl;
    CanteraDouble** a = m_lu_col_ptrs.data();
    SUNDlsMat_bandGBTRS(a, static_cast<long int>(nColumns()), smu, nl,
                        m_ipiv->data.data(), b.data());
    m_info = 0;
#endif
}

ostream& operator<<(ostream& s, const BandMatrix& m)
{
    for (size_t i = 0; i < m.nRows(); i++) {
        s << m(i, 0);
        for (size_t j = 1; j < m.nColumns(); j++) {
            s << ", " << m(i,j);
        }
        s << endl;
    }
    return s;
}

CanteraDouble BandMatrix::rcond(CanteraDouble a1norm)
{
    iwork_.resize(m_n);
    work_.resize(3 * m_n);

    if (m_factored != 1) {
        throw CanteraError("BandMatrix::rcond", "matrix isn't factored correctly");
    }

#if CT_USE_LAPACK
    size_t ldab = (2 *m_kl + m_ku + 1);
    int rinfo = 0;
    CanteraDouble rcond = ct_dgbcon('1', m_n, m_kl, m_ku, ludata.data(),
        ldab, m_ipiv->data.data(), a1norm, work_.data(), iwork_.data(), rinfo);
    if (rinfo != 0) {
        throw CanteraError("BandMatrix::rcond", "DGBCON returned INFO = {}", rinfo);
    }
    return rcond;
#else
    throw CanteraError("BandMatrix::rcond", "not implemented when LAPACK is missing");
#endif
}

int BandMatrix::factorAlgorithm() const
{
    return 0;
}

CanteraDouble BandMatrix::oneNorm() const
{
    CanteraDouble value = 0.0;
    for (size_t j = 0; j < m_n; j++) {
        CanteraDouble sum = 0.0;
        size_t start = (j >= m_ku) ? j - m_ku : 0;
        size_t stop = std::min(j + m_kl + 1, m_n);
        for (size_t i = start; i < stop; i++) {
            sum += std::abs(_value(i,j));
        }
        value = std::max(sum, value);
    }
    return value;
}

size_t BandMatrix::checkRows(CanteraDouble& valueSmall) const
{
    valueSmall = 1.0E300;
    size_t iSmall = npos;
    for (size_t i = 0; i < m_n; i++) {
        CanteraDouble valueS = 0.0;
        size_t start = (i > m_kl) ? i - m_kl : 0;
        size_t stop = std::min(i + m_ku + 1, m_n);
        for (size_t j = start; j < stop; j++) {
            valueS = std::max(fabs(_value(i,j)), valueS);
        }
        if (valueS < valueSmall) {
            iSmall = i;
            valueSmall = valueS;
            if (valueSmall == 0.0) {
                return iSmall;
            }
        }
    }
    return iSmall;
}

size_t BandMatrix::checkColumns(CanteraDouble& valueSmall) const
{
    valueSmall = 1.0E300;
    size_t jSmall = npos;
    for (size_t j = 0; j < m_n; j++) {
        CanteraDouble valueS = 0.0;
        size_t start = (j > m_ku) ? j - m_ku : 0;
        size_t stop = std::min(j + m_kl + 1, m_n);
        for (size_t i = start; i < stop; i++) {
            valueS = std::max(fabs(_value(i,j)), valueS);
        }
        if (valueS < valueSmall) {
            jSmall = j;
            valueSmall = valueS;
            if (valueSmall == 0.0) {
                return jSmall;
            }
        }
    }
    return jSmall;
}

}
