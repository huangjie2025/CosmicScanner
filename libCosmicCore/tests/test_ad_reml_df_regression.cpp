// Regression test: REML degrees of freedom in the AD variance model.
//
// Guards against the double subtraction of the fixed-effect dimension in
// EigenVceAD::profileLogL. After the covariate projection the data live in an
// m = n - rank(X) dimensional space; the profile REML must use n_eff = m,
// NOT m - n_covars (= n - 2*rank(X)).
//
// Coverage:
//   1. EigenVceAD(KD with truth sigma_D = 0) degenerate to the additive
//      EigenVce reference: sigma_A^2, sigma_E^2 and the variance ratio eta
//      must match within tight tolerance.
//   2. EigenVceAD matches an independent projected-profile-REML reference
//      implemented directly in this file, using n_eff = m = n - rank(X).
//   3. Verifies rank(X) == 4 and m == n - rank(X) for the test design.
//
// All checks throw (Release-safe, not affected by NDEBUG).

#include "eigen_vce_ad.h"
#include "eigen_vce.h"

#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

Eigen::MatrixXd buildGRMs(int n, int m, Eigen::MatrixXd& K_A, Eigen::MatrixXd& K_D,
                          unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<> freq_dist(0.1, 0.5);

    Eigen::MatrixXd Z(n, m);
    for (int j = 0; j < m; ++j) {
        double p = freq_dist(gen);
        std::uniform_real_distribution<> u_dist(0.0, 1.0);
        for (int i = 0; i < n; ++i) {
            double u = u_dist(gen);
            if (u < (1.0 - p) * (1.0 - p)) Z(i, j) = 0.0;
            else if (u < (1.0 - p) * (1.0 - p) + 2.0 * p * (1.0 - p)) Z(i, j) = 1.0;
            else Z(i, j) = 2.0;
        }
    }

    Eigen::VectorXd p_vec = Z.colwise().mean() / 2.0;

    Eigen::MatrixXd Z_c = Z;
    for (int j = 0; j < m; ++j) Z_c.col(j).array() -= 2.0 * p_vec(j);
    double scale = 0.0;
    for (int j = 0; j < m; ++j) scale += 2.0 * p_vec(j) * (1.0 - p_vec(j));
    if (scale < 1e-10) scale = 1.0;
    K_A = (Z_c * Z_c.transpose()) / scale;

    Eigen::MatrixXd D(n, m);
    for (int j = 0; j < m; ++j) {
        double p = p_vec(j);
        double het_freq = 2.0 * p * (1.0 - p);
        for (int i = 0; i < n; ++i)
            D(i, j) = (Z(i, j) == 1.0) ? (1.0 - het_freq) : (-het_freq);
    }
    double d_scale = 0.0;
    for (int j = 0; j < m; ++j) {
        double p = p_vec(j);
        d_scale += 2.0 * p * (1.0 - p) * (1.0 - 2.0 * p * (1.0 - p));
    }
    if (d_scale < 1e-10) d_scale = 1.0;
    K_D = (D * D.transpose()) / d_scale;
    return Z_c;
}

// X = [1 | 3 independent N(0,1) covariates] (4 fixed-effect columns).
Eigen::MatrixXf makeDesign(int n, std::mt19937& rng) {
    std::normal_distribution<> dist(0.0, 1.0);
    Eigen::MatrixXf X(n, 4);
    X.col(0).setOnes();
    for (int r = 0; r < n; ++r)
        for (int c = 1; c < 4; ++c) X(r, c) = static_cast<float>(dist(rng));
    return X;
}

Eigen::VectorXd randn(int n, std::mt19937& rng) {
    std::normal_distribution<> dist(0.0, 1.0);
    Eigen::VectorXd v(n);
    for (int i = 0; i < n; ++i) v(i) = dist(rng);
    return v;
}

// Draw u ~ N(0, s2 * K).
Eigen::VectorXd draw_gaussian_matrix(const Eigen::MatrixXd& K, double s2, std::mt19937& rng) {
    const int n = static_cast<int>(K.rows());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(K);
    Eigen::VectorXd sqrtD = es.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    return std::sqrt(s2) * es.eigenvectors() * sqrtD.asDiagonal() * randn(n, rng);
}

struct RefReml {
    double s2a = 0.0;
    double s2d = 0.0;
    double s2e = 0.0;
    double logL = -std::numeric_limits<double>::infinity();
};

// Independent projected-profile-REML reference with the CORRECT degrees of
// freedom n_eff = m = n - rank(X). Implemented directly on the projected
// data (HouseholderQR null space + K_A eigenbasis), not via EigenVceAD.
RefReml referenceProfileReml(const Eigen::VectorXd& y, const Eigen::MatrixXf& X,
                             const Eigen::MatrixXd& K_A, const Eigen::MatrixXd& K_D, int n,
                             int rank_x) {
    const int p = static_cast<int>(X.cols());
    require(p == rank_x, "referenceProfileReml: expected full-column-rank design");

    Eigen::MatrixXd Xd = X.cast<double>();
    Eigen::HouseholderQR<Eigen::MatrixXd> qr(Xd);
    const int m = n - p;
    Eigen::MatrixXd A_const =
        (qr.householderQ() * Eigen::MatrixXd::Identity(n, n)).rightCols(m);
    Eigen::MatrixXd A = A_const;

    require(A.cols() == m, "referenceProfileReml: projection dimension");
    require(A.cols() == n - rank_x, "referenceProfileReml: m must equal n - rank(X)");

    Eigen::VectorXd yt = A.transpose() * y;
    Eigen::MatrixXd KAt = A.transpose() * K_A * A;
    Eigen::MatrixXd KDt = A.transpose() * K_D * A;

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esA(KAt);
    Eigen::VectorXd D_A = esA.eigenvalues();
    for (int i = 0; i < D_A.size(); ++i)
        if (D_A[i] < 0) D_A[i] = 0;
    Eigen::MatrixXd U_A = esA.eigenvectors();
    Eigen::MatrixXd KD_rot = U_A.transpose() * KDt * U_A;
    Eigen::VectorXd Uty = U_A.transpose() * yt;

    const double n_eff = static_cast<double>(m);  // = n - rank(X)

    auto profile = [&](double log_eta_a, double log_eta_d) -> double {
        const double eta_a = std::pow(10.0, log_eta_a);
        const double eta_d = std::pow(10.0, log_eta_d);
        Eigen::MatrixXd V_rot = eta_d * KD_rot;
        V_rot.diagonal() += D_A;
        V_rot.diagonal().array() += eta_a;

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esV(V_rot);
        Eigen::VectorXd D_V = esV.eigenvalues();
        for (int i = 0; i < D_V.size(); ++i)
            if (D_V[i] < 1e-20) D_V[i] = 1e-20;

        Eigen::VectorXd Uty_W = esV.eigenvectors().transpose() * Uty;
        double quad = (Uty_W.array().square() /
                       D_V.array()).sum();
        double s2g = quad / n_eff;
        double log_det = D_V.array().cwiseMax(1e-300).log().sum();
        return -0.5 * (log_det + n_eff * std::log(s2g) + n_eff);
    };

    auto golden = [&](double log_other, bool optimize_a, double& out_log_eta) {
        auto evalAt = [&](double log_eta) {
            return profile(optimize_a ? log_eta : log_other,
                           optimize_a ? log_other : log_eta);
        };
        double lo = -5.0, hi = 5.0;
        double gr = (std::sqrt(5.0) + 1.0) / 2.0;
        double c = hi - (hi - lo) / gr;
        double d = lo + (hi - lo) / gr;
        double fc = evalAt(c);
        double fd = evalAt(d);
        while (std::abs(c - d) > 1e-6) {
            if (fc > fd) {
                hi = d; d = c; fd = fc;
                c = hi - (hi - lo) / gr;
                fc = evalAt(c);
            } else {
                lo = c; c = d; fc = fd;
                d = lo + (hi - lo) / gr;
                fd = evalAt(d);
            }
        }
        out_log_eta = (lo + hi) / 2.0;
    };

    double log_eta_a = -0.5;
    double log_eta_d = -5.0;
    for (int iter = 0; iter < 200; ++iter) {
        double prev_a = log_eta_a, prev_d = log_eta_d;
        golden(log_eta_d, true, log_eta_a);
        golden(log_eta_a, false, log_eta_d);
        if (std::abs(log_eta_a - prev_a) + std::abs(log_eta_d - prev_d) < 1e-6) break;
    }

    const double eta_a = std::pow(10.0, log_eta_a);
    const double eta_d = std::pow(10.0, log_eta_d);
    Eigen::MatrixXd V_rot = eta_d * KD_rot;
    V_rot.diagonal() += D_A;
    V_rot.diagonal().array() += eta_a;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esV(V_rot);
    Eigen::VectorXd D_V = esV.eigenvalues();
    for (int i = 0; i < D_V.size(); ++i)
        if (D_V[i] < 1e-20) D_V[i] = 1e-20;
    Eigen::VectorXd Uty_W = esV.eigenvectors().transpose() * Uty;
    double quad = (Uty_W.array().square() / D_V.array()).sum();

    RefReml r;
    r.s2a = quad / n_eff;
    r.s2d = r.s2a * eta_d;
    r.s2e = r.s2a * eta_a;
    double log_det = D_V.array().cwiseMax(1e-300).log().sum();
    r.logL = -0.5 * (log_det + n_eff * std::log(r.s2a) + n_eff);
    return r;
}

void testSigmaDZeroDegeneratesToAdditive() {
    std::cout << "=== DF regression 1: sigma_D=0 degenerates to additive EigenVce (p=4) ===" << std::endl;

    const int n = 200;
    const int m = 600;
    std::mt19937 rng(11);

    Eigen::MatrixXd K_A, K_D;
    buildGRMs(n, m, K_A, K_D, 4242);
    Eigen::MatrixXf X = makeDesign(n, rng);

    Eigen::VectorXd u_a = draw_gaussian_matrix(K_A, 0.25, rng);
    Eigen::VectorXd e = draw_gaussian_matrix(Eigen::MatrixXd::Identity(n, n), 1.0, rng);
    Eigen::VectorXd y = u_a + e;  // no dominance

    cosmic::EigenVce vce_ref;
    vce_ref.prepare(y, X, K_A);
    vce_ref.runNullModel();
    const double ref_s2g = vce_ref.getSigma2g();
    const double ref_s2e = vce_ref.getSigma2e();
    const double ref_delta = vce_ref.getDelta();

    cosmic::EigenVceAD::Options opts;
    opts.verbose = false;
    opts.max_em_iter = 200;
    cosmic::EigenVceAD vce_ad(opts);
    vce_ad.prepare(y, X, K_A, K_D);
    vce_ad.runNullModel();

    const double ad_s2a = vce_ad.getSigma2a();
    const double ad_s2d = vce_ad.getSigma2d();
    const double ad_s2e = vce_ad.getSigma2e();
    const double ad_eta = ad_s2e / ad_s2a;

    std::cout << "  additive ref: s2g=" << ref_s2g << " s2e=" << ref_s2e
              << " delta=" << ref_delta << std::endl;
    std::cout << "  AD VCE:       s2a=" << ad_s2a << " s2d=" << ad_s2d
              << " s2e=" << ad_s2e << " eta_a=" << ad_eta << std::endl;

    require(ad_s2d < 0.05, "AD: spurious sigma_D^2 < 0.05");
    require(std::fabs(ad_s2a - ref_s2g) / ref_s2g < 0.02,
            "AD sigma_A^2 within 2% of additive reference");
    require(std::fabs(ad_s2e - ref_s2e) / ref_s2e < 0.02,
            "AD sigma_E^2 within 2% of additive reference");
    require(ref_delta > 0.0 && std::fabs(ad_eta - ref_delta) / ref_delta < 0.02,
            "AD variance ratio eta within 2% of additive delta");

    std::cout << "  PASS: zero-dominance degeneracy matches additive reference (p=4, n=200)\n" << std::endl;
}

void testMatchesIndependentProfileReml() {
    std::cout << "=== DF regression 2: EigenVceAD matches independent profile REML with n_eff=m (p=4) ===" << std::endl;

    const int n = 200;
    const int m = 600;
    std::mt19937 rng(33);

    Eigen::MatrixXd K_A, K_D;
    buildGRMs(n, m, K_A, K_D, 4242);
    Eigen::MatrixXf X = makeDesign(n, rng);

    Eigen::VectorXd u_a = draw_gaussian_matrix(K_A, 0.22, rng);
    Eigen::VectorXd u_d = draw_gaussian_matrix(K_D, 0.12, rng);
    Eigen::VectorXd e = draw_gaussian_matrix(Eigen::MatrixXd::Identity(n, n), 0.7, rng);
    Eigen::VectorXd y = u_a + u_d + e;  // additivity + dominance present

    // rank(X) must be == 4 by construction (intercept + 3 independent covariates)
    Eigen::FullPivLU<Eigen::MatrixXf> lu(X);
    const int rank_x = static_cast<int>(lu.rank());
    const int m_proj = n - rank_x;
    std::cout << "  design: n=" << n << " X cols=" << X.cols()
              << " rank(X)=" << rank_x << " -> m = n - rank(X) = " << m_proj << std::endl;
    require(rank_x == 4, "rank(X) must be 4 for this test design");
    require(m_proj == n - 4, "m = n - rank(X)");

    cosmic::EigenVceAD::Options opts;
    opts.verbose = false;
    opts.max_em_iter = 200;
    cosmic::EigenVceAD vce_ad(opts);
    vce_ad.prepare(y, X, K_A, K_D);
    vce_ad.runNullModel();

    const RefReml ref = referenceProfileReml(y, X, K_A, K_D, n, rank_x);

    const double ad_s2a = vce_ad.getSigma2a();
    const double ad_s2d = vce_ad.getSigma2d();
    const double ad_s2e = vce_ad.getSigma2e();

    std::cout << "  AD VCE:   s2a=" << ad_s2a << " s2d=" << ad_s2d
              << " s2e=" << ad_s2e << " logL=" << vce_ad.getLogLikelihood() << std::endl;
    std::cout << "  ref (n_eff=m): s2a=" << ref.s2a << " s2d=" << ref.s2d
              << " s2e=" << ref.s2e << " logL=" << ref.logL << std::endl;

    require(std::fabs(ad_s2a - ref.s2a) / ref.s2a < 0.001,
            "sigma_A^2 within 0.1% of independent profile REML (n_eff=m)");
    require(std::fabs(ad_s2d - ref.s2d) / ref.s2d < 0.001,
            "sigma_D^2 within 0.1% of independent profile REML (n_eff=m)");
    require(std::fabs(ad_s2e - ref.s2e) / ref.s2e < 0.001,
            "sigma_E^2 within 0.1% of independent profile REML (n_eff=m)");
    require(std::fabs(vce_ad.getLogLikelihood() - ref.logL) < 0.001,
            "logL within 0.001 of independent profile REML (n_eff=m)");
    require(std::isfinite(ref.logL), "reference logL finite");

    std::cout << "  PASS: AD matches independent profile REML with effective df = m = "
              << m_proj << "\n" << std::endl;
}

}  // namespace

int main() {
    try {
        testSigmaDZeroDegeneratesToAdditive();
        testMatchesIndependentProfileReml();
        std::cout << "ALL AD REML DF REGRESSION CHECKS PASSED" << std::endl;
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "FAILED: " << ex.what() << std::endl;
        return 1;
    }
}