#pragma once
#include <Eigen/Dense>
#include <limits>
#include <stdexcept>
namespace cosmic { namespace detail {
// Coordinate caches only; original likelihood and preparation stay unchanged.
inline bool fast_dominance_prepare() {
#ifdef COSMIC_LAPACKE_DSYEVD
    return true;
#else
    return false;
#endif
}
inline void dominance_eigen(const Eigen::MatrixXd& matrix,
                            Eigen::VectorXd& values,Eigen::MatrixXd& vectors) {
#ifdef COSMIC_LAPACKE_DSYEVD
    if(matrix.rows()!=matrix.cols()||matrix.rows()>std::numeric_limits<lapack_int>::max())
        throw std::invalid_argument("AD spectral workspace dimensions");
    vectors=matrix;values.resize(matrix.rows());
    if(!matrix.rows())return;
    const lapack_int n=static_cast<lapack_int>(matrix.rows());
    const lapack_int status=LAPACKE_dsyevd(LAPACK_COL_MAJOR,'V','L',n,vectors.data(),n,values.data());
    if(status)throw std::runtime_error("AD full-spectrum DSYEVD failed");
#else
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix);
    if(solver.info()!=Eigen::Success)throw std::runtime_error("AD eigensolver failed");
    values=solver.eigenvalues();vectors=solver.eigenvectors();
#endif
}
} }
