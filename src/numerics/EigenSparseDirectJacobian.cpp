//! @file EigenSparseDirectJacobian.cpp

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/numerics/EigenSparseDirectJacobian.h"
#include "cantera/numerics/eigen_dense.h"

namespace Cantera
{

#if AD_ENABLED

namespace {

//! Sparse LU factors of a matrix with plain double elements
class PassiveSparseLU : public PassiveFactors
{
public:
    void factor(const Eigen::SparseMatrix<double>& matrix) {
        m_solver.compute(matrix);
        check("EigenSparseDirectJacobian::factorize");
    }

    void solve(vector<double>& b) const override {
        Eigen::Map<Eigen::VectorXd> v(b.data(), b.size());
        v = m_solver.solve(v).eval();
        check("EigenSparseDirectJacobian::solve");
    }

    void solveTranspose(vector<double>& b) const override {
        Eigen::Map<Eigen::VectorXd> v(b.data(), b.size());
        v = m_solver.transpose().solve(v).eval();
        check("EigenSparseDirectJacobian::solve");
    }

private:
    void check(const string& method) const {
        if (m_solver.info() != Eigen::Success) {
            throw CanteraError(method, "error code: {}",
                               static_cast<int>(m_solver.info()));
        }
    }

    //! SparseLU::transpose() is not const
    mutable Eigen::SparseLU<Eigen::SparseMatrix<double>> m_solver;
};

}

void EigenSparseDirectJacobian::factorize()
{
    m_matrix.makeCompressed();
    vector<Eigen::Triplet<double>> trips;
    trips.reserve(m_matrix.nonZeros());
    for (int k = 0; k < m_matrix.outerSize(); k++) {
        for (Eigen::SparseMatrix<CanteraDouble>::InnerIterator it(m_matrix, k); it; ++it) {
            trips.emplace_back(it.row(), it.col(), castToPassiveDouble(it.value()));
        }
    }
    Eigen::SparseMatrix<double> matrix(m_matrix.rows(), m_matrix.cols());
    matrix.setFromTriplets(trips.begin(), trips.end());
    auto factors = make_shared<PassiveSparseLU>();
    factors->factor(matrix);
    m_factors = factors;
}

void EigenSparseDirectJacobian::solve(span<const CanteraDouble> b, span<CanteraDouble> x)
{
    if (!m_factors) {
        throw CanteraError("EigenSparseDirectJacobian::solve",
                           "Matrix has not been factorized.");
    }
    ADMatrixElements active;
    for (int k = 0; k < m_matrix.outerSize(); k++) {
        for (Eigen::SparseMatrix<CanteraDouble>::InnerIterator it(m_matrix, k); it; ++it) {
            if (adIsActive(it.value())) {
                active.add(it.row(), it.col(), it.value());
            }
        }
    }
    adLinearSolve(m_factors, active, b.first(m_dim), x.first(m_dim));
}

#else

void EigenSparseDirectJacobian::factorize()
{
    m_matrix.makeCompressed();
    // analyze and factorize
    m_solver.compute(m_matrix);
    // check for errors
    if (m_solver.info() != Eigen::Success) {
        throw CanteraError("EigenSparseDirectJacobian::factorize",
                           "error code: {}", static_cast<int>(m_solver.info()));
    }
}

void EigenSparseDirectJacobian::solve(span<const CanteraDouble> b, span<CanteraDouble> x)
{
    MappedVector(x.data(), m_dim) = m_solver.solve(ConstMappedVector(b.data(), m_dim));
    // check for errors
    if (m_solver.info() != Eigen::Success) {
        throw CanteraError("EigenSparseDirectJacobian::solve",
                           "error code: {}", static_cast<int>(m_solver.info()));
    }
}

#endif

}
