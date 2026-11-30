#include "eigen_vce_ad.h"
#include "eigen_vce.h"

#include <Eigen/Dense>
#include <cassert>
#include <cmath>
#include <iostream>
#include <random>
#include <limits>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

Eigen::MatrixXd makePD(int n, unsigned seed) {
    std::mt19937 gen(seed);
    std::normal_distribution<> dist(0.0, 1.0);
    Eigen::MatrixXd X(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            X(i, j) = dist(gen);
    return X * X.transpose() / n + 0.1 * Eigen::MatrixXd::Identity(n, n);
}

void buildGRMs(int n, int m, Eigen::MatrixXd& K_A, Eigen::MatrixXd& K_D, unsigned seed) {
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
    for (int j = 0; j < m; ++j) {
        Z_c.col(j).array() -= 2.0 * p_vec(j);
    }
    double scale = 0.0;
    for (int j = 0; j < m; ++j) {
        scale += 2.0 * p_vec(j) * (1.0 - p_vec(j));
    }
    if (scale < 1e-10) scale = 1.0;
    K_A = (Z_c * Z_c.transpose()) / scale;

    Eigen::MatrixXd D(n, m);
    for (int j = 0; j < m; ++j) {
        double p = p_vec(j);
        double het_freq = 2.0 * p * (1.0 - p);
        for (int i = 0; i < n; ++i) {
            D(i, j) = (Z(i, j) == 1.0) ? (1.0 - het_freq) : (-het_freq);
        }
    }
    double d_scale = 0.0;
    for (int j = 0; j < m; ++j) {
        double p = p_vec(j);
        d_scale += 2.0 * p * (1.0 - p) * (1.0 - 2.0 * p * (1.0 - p));
    }
    if (d_scale < 1e-10) d_scale = 1.0;
    K_D = (D * D.transpose()) / d_scale;
}

// Generate n i.i.d. N(0,1) using rng
Eigen::VectorXd randn(int n, std::mt19937& rng) {
    std::normal_distribution<> dist(0.0, 1.0);
    Eigen::VectorXd v(n);
    for (int i = 0; i < n; ++i) v(i) = dist(rng);
    return v;
}

// ==========================================================================
// Test 1: sigma_D=0 degenerates to ordinary LMM
// ==========================================================================
void test_sigmaD_zero_degenerates_to_lmm() {
    std::cout << "=== Test: sigma_D=0 degenerates to ordinary LMM ===" << std::endl;

    const int n = 200;
    const int m = 500;
    const double true_sigma_A = 0.5;
    const double true_sigma_e = 1.0;

    Eigen::MatrixXd K_A, K_D;
    buildGRMs(n, m, K_A, K_D, 42);

    // Simulate phenotype: y = u_A + e (no dominance)
    std::mt19937 rng(123);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_A(K_A);
    Eigen::VectorXd sqrt_D = es_A.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd U = es_A.eigenvectors();

    Eigen::VectorXd u_A = true_sigma_A * U * sqrt_D.asDiagonal() * randn(n, rng);
    Eigen::VectorXd e = true_sigma_e * randn(n, rng);
    Eigen::VectorXd y = u_A + e;

    Eigen::MatrixXf X = Eigen::MatrixXf::Ones(n, 1);

    // Run single-component VCE (reference)
    cosmic::EigenVce vce_ref;
    vce_ref.prepare(y, X, K_A);
    vce_ref.runNullModel();
    double ref_sigma_A = vce_ref.getSigma2g();
    double ref_sigma_e = vce_ref.getSigma2e();

    // Run AD VCE
    cosmic::EigenVceAD::Options opts;
    opts.verbose = true;
    opts.max_em_iter = 100;
    cosmic::EigenVceAD vce_ad(opts);
    vce_ad.prepare(y, X, K_A, K_D);
    vce_ad.runNullModel();

    double ad_sigma_A = vce_ad.getSigma2a();
    double ad_sigma_D = vce_ad.getSigma2d();
    double ad_sigma_e = vce_ad.getSigma2e();

    std::cout << "  Reference (single VCE):  sigma_A^2=" << ref_sigma_A << ", sigma_e^2=" << ref_sigma_e << std::endl;
    std::cout << "  AD VCE:                  sigma_A^2=" << ad_sigma_A
              << ", sigma_D^2=" << ad_sigma_D
              << ", sigma_e^2=" << ad_sigma_e << std::endl;
    std::cout << "  True:                    sigma_A^2=" << (true_sigma_A * true_sigma_A)
              << ", sigma_D^2=0"
              << ", sigma_e^2=" << (true_sigma_e * true_sigma_e) << std::endl;

    assert(ad_sigma_D < 0.05);
    std::cout << "  PASS: sigma_D^2 < 0.05 (got " << ad_sigma_D << ")" << std::endl;

    double a_ratio = ad_sigma_A / ref_sigma_A;
    assert(a_ratio > 0.6 && a_ratio < 1.6);
    std::cout << "  PASS: sigma_A^2 within 60% of reference (ratio=" << a_ratio << ")" << std::endl;

    double e_ratio = ad_sigma_e / ref_sigma_e;
    assert(e_ratio > 0.6 && e_ratio < 1.6);
    std::cout << "  PASS: sigma_e^2 within 60% of reference (ratio=" << e_ratio << ")" << std::endl;

    assert(std::isfinite(vce_ad.getLogLikelihood()));
    std::cout << "  PASS: logL is finite (" << vce_ad.getLogLikelihood() << ")" << std::endl;

    std::cout << std::endl;
}

// ==========================================================================
// Test 2: Known simulation recovers variance ratios
// ==========================================================================
void test_known_simulation_recovers_ratios() {
    std::cout << "=== Test: Known simulation recovers variance ratios ===" << std::endl;

    const int n = 300;
    const int m = 800;
    const double true_h2_A = 0.30;
    const double true_h2_D = 0.10;

    Eigen::MatrixXd K_A, K_D;
    buildGRMs(n, m, K_A, K_D, 77);

    std::mt19937 rng(456);

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_A(K_A);
    Eigen::VectorXd sqrt_D_A = es_A.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd U_A = es_A.eigenvectors();
    double sigma_A_true = std::sqrt(true_h2_A);
    Eigen::VectorXd u_A = sigma_A_true * U_A * sqrt_D_A.asDiagonal() * randn(n, rng);

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_D(K_D);
    Eigen::VectorXd sqrt_D_D = es_D.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd U_D = es_D.eigenvectors();
    double sigma_D_true = std::sqrt(true_h2_D);
    Eigen::VectorXd u_D = sigma_D_true * U_D * sqrt_D_D.asDiagonal() * randn(n, rng);

    double sigma_e_true = std::sqrt(1.0 - true_h2_A - true_h2_D);
    Eigen::VectorXd e = sigma_e_true * randn(n, rng);

    Eigen::VectorXd y = u_A + u_D + e;

    Eigen::MatrixXf X = Eigen::MatrixXf::Ones(n, 1);

    cosmic::EigenVceAD::Options opts;
    opts.verbose = false;
    opts.max_em_iter = 100;
    cosmic::EigenVceAD vce_ad(opts);
    vce_ad.prepare(y, X, K_A, K_D);
    vce_ad.runNullModel();

    double est_sigma_A = vce_ad.getSigma2a();
    double est_sigma_D = vce_ad.getSigma2d();
    double est_sigma_e = vce_ad.getSigma2e();

    double true_sigma_A2 = sigma_A_true * sigma_A_true;
    double true_sigma_D2 = sigma_D_true * sigma_D_true;
    double true_sigma_e2 = sigma_e_true * sigma_e_true;

    std::cout << "  Estimated:  sigma_A^2=" << est_sigma_A
              << ", sigma_D^2=" << est_sigma_D
              << ", sigma_e^2=" << est_sigma_e << std::endl;
    std::cout << "  True:       sigma_A^2=" << true_sigma_A2
              << ", sigma_D^2=" << true_sigma_D2
              << ", sigma_e^2=" << true_sigma_e2 << std::endl;

    double est_total = est_sigma_A + est_sigma_D + est_sigma_e;
    double true_total = true_sigma_A2 + true_sigma_D2 + true_sigma_e2;

    double est_h2_A = est_sigma_A / est_total;
    double est_h2_D = est_sigma_D / est_total;
    double true_h2_A_share = true_sigma_A2 / true_total;
    double true_h2_D_share = true_sigma_D2 / true_total;

    std::cout << "  Estimated h2_A share: " << est_h2_A << " (true: " << true_h2_A_share << ")" << std::endl;
    std::cout << "  Estimated h2_D share: " << est_h2_D << " (true: " << true_h2_D_share << ")" << std::endl;

    double h2_A_err = std::abs(est_h2_A - true_h2_A_share) / true_h2_A_share;
    double h2_D_err = std::abs(est_h2_D - true_h2_D_share) / true_h2_D_share;

    std::cout << "  h2_A relative error: " << h2_A_err << std::endl;
    std::cout << "  h2_D relative error: " << h2_D_err << std::endl;

    assert(h2_A_err < 0.25);
    std::cout << "  PASS: h2_A within 25%" << std::endl;

    assert(h2_D_err < 0.40);
    std::cout << "  PASS: h2_D within 40% (dominance harder to estimate)" << std::endl;

    double total_ratio = est_total / true_total;
    assert(total_ratio > 0.5 && total_ratio < 1.8);
    std::cout << "  PASS: total variance within 80% (ratio=" << total_ratio << ")" << std::endl;

    assert(std::isfinite(vce_ad.getLogLikelihood()));
    assert(vce_ad.getLogLikelihood() > -1e10);
    std::cout << "  PASS: logL=" << vce_ad.getLogLikelihood() << std::endl;

    std::cout << std::endl;
}

// ==========================================================================
// Test 3: fixedComponents produces valid decomposition
// ==========================================================================
void test_fixed_components() {
    std::cout << "=== Test: fixedComponents produces valid decomposition ===" << std::endl;

    const int n = 100;
    Eigen::MatrixXd K_A = makePD(n, 100);
    Eigen::MatrixXd K_D = makePD(n, 200);

    Eigen::VectorXd y = Eigen::VectorXd::Random(n);
    Eigen::MatrixXf X = Eigen::MatrixXf::Ones(n, 1);

    cosmic::EigenVceAD::Options opts;
    opts.verbose = false;
    const Eigen::VectorXd y_before = y;
    const Eigen::MatrixXd K_A_before = K_A;
    const Eigen::MatrixXd K_D_before = K_D;

    cosmic::EigenVceAD vce(opts);
    vce.prepare(y, X, K_A, K_D);
    vce.fixedComponents(0.5, 0.2, 1.0);

    require(vce.converged(), "fixedComponents did not converge");
    require(vce.getLogLikelihood() > -1e10, "fixedComponents returned invalid logL");
    require(vce.getEigenvalues().size() == n - X.cols(), "unexpected projected eigenvalue count");
    require(vce.getEigenvalues().minCoeff() >= -1e-10, "negative covariance eigenvalue");

    const Eigen::VectorXd eigenvalues_first = vce.getEigenvalues();
    const Eigen::MatrixXd projected_w_first = vce.getProjectedW();
    const Eigen::VectorXd uty_first = vce.getUty();
    const Eigen::MatrixXd utx_first = vce.getUtX();
    const double logl_first = vce.getLogLikelihood();

    vce.fixedComponents(0.5, 0.2, 1.0);

    const double tolerance = 1e-12;
    require((vce.getEigenvalues() - eigenvalues_first).cwiseAbs().maxCoeff() <= tolerance,
            "repeated decomposition changed eigenvalues");
    require((vce.getProjectedW() - projected_w_first).cwiseAbs().maxCoeff() <= tolerance,
            "repeated decomposition changed rotation matrix");
    require((vce.getUty() - uty_first).cwiseAbs().maxCoeff() <= tolerance,
            "repeated decomposition changed rotated phenotype");
    require(vce.getUtX().rows() == utx_first.rows() && vce.getUtX().cols() == utx_first.cols(),
            "repeated decomposition changed rotated covariate dimensions");
    require(std::abs(vce.getLogLikelihood() - logl_first) <= tolerance,
            "repeated decomposition changed log-likelihood");
    require((y - y_before).cwiseAbs().maxCoeff() == 0.0, "input phenotype was modified");
    require((K_A - K_A_before).cwiseAbs().maxCoeff() == 0.0, "input additive GRM was modified");
    require((K_D - K_D_before).cwiseAbs().maxCoeff() == 0.0, "input dominance GRM was modified");

    std::cout << "  PASS: repeated fixedComponents calls are identical" << std::endl;
    std::cout << "  logL=" << vce.getLogLikelihood()
              << ", eigenvalues min=" << vce.getEigenvalues().minCoeff()
              << ", max=" << vce.getEigenvalues().maxCoeff() << std::endl;
    std::cout << std::endl;
}

// ==========================================================================
// Test 4: convergence status reflects real optimizer termination
// ==========================================================================
void test_convergence_status_reported() {
    std::cout << "=== Test: convergence status reflects real optimizer termination ===" << std::endl;

    const int n = 200;
    const int m = 500;
    const double true_sigma_A = 0.5;
    const double true_sigma_D = 0.3;
    const double true_sigma_e = 1.0;

    Eigen::MatrixXd K_A, K_D;
    buildGRMs(n, m, K_A, K_D, 7);

    std::mt19937 rng(99);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_A(K_A);
    Eigen::VectorXd sqrt_D_A = es_A.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd U_A = es_A.eigenvectors();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_D(K_D);
    Eigen::VectorXd sqrt_D_D = es_D.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd U_D = es_D.eigenvectors();

    Eigen::VectorXd u_A = true_sigma_A * U_A * sqrt_D_A.asDiagonal() * randn(n, rng);
    Eigen::VectorXd u_D = true_sigma_D * U_D * sqrt_D_D.asDiagonal() * randn(n, rng);
    Eigen::VectorXd e = true_sigma_e * randn(n, rng);
    Eigen::VectorXd y = u_A + u_D + e;
    Eigen::MatrixXf X = Eigen::MatrixXf::Ones(n, 1);

    cosmic::EigenVceAD::Options opts;
    opts.verbose = false;

    // Converged case: default iteration budget is sufficient.
    opts.max_em_iter = 100;
    opts.tol = 1e-6;
    cosmic::EigenVceAD vce_converged(opts);
    vce_converged.prepare(y, X, K_A, K_D);
    vce_converged.runNullModel();
    require(vce_converged.converged(),
            "optimizer should report converged=true when tolerance is met before maxit");
    require(vce_converged.lastIterations() >= 1 && vce_converged.lastIterations() <= 100,
            "converged run should record a valid iteration count");
    std::cout << "  converged=true, iterations=" << vce_converged.lastIterations() << std::endl;

    // Forced non-convergence: a single CD sweep cannot reach tol=1e-6.
    opts.max_em_iter = 1;
    cosmic::EigenVceAD vce_starved(opts);
    vce_starved.prepare(y, X, K_A, K_D);
    vce_starved.runNullModel();
    require(!vce_starved.converged(),
            "exhausted maxit must be reported as not converged");
    require(vce_starved.lastIterations() == 1,
            "exhausted run should record exactly the sweeps performed");
    std::cout << "  forced non-convergence: converged=false, iterations="
              << vce_starved.lastIterations() << std::endl;

    // init-only maxit=0: no sweep performed, reported not converged.
    opts.max_em_iter = 0;
    cosmic::EigenVceAD vce_init(opts);
    vce_init.prepare(y, X, K_A, K_D);
    vce_init.runNullModel();
    require(!vce_init.converged(), "maxit=0 (init-only) must not be reported as converged");
    require(vce_init.lastIterations() == 0,
            "maxit=0 run should record zero sweeps");
    std::cout << "  init-only: converged=false, iterations=0" << std::endl;

    std::cout << "  PASS: convergence/iteration status is reported truthfully" << std::endl;
    std::cout << std::endl;
}

} // anonymous namespace

int main() {
    test_sigmaD_zero_degenerates_to_lmm();
    test_known_simulation_recovers_ratios();
    test_fixed_components();
    test_convergence_status_reported();

    std::cout << "All EigenVceAD tests PASSED." << std::endl;
    return 0;
}
