#include "eigen_vce_ad.h"
#include "eigen_vce.h"
#include <Eigen/Dense>
#include <iostream>
#include <random>
#include <cmath>
#include <iomanip>
#include <vector>
#include <algorithm>

namespace {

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
    for (int j = 0; j < m; ++j) Z_c.col(j).array() -= 2.0 * p_vec(j);
    double scale = 0.0;
    for (int j = 0; j < m; ++j) scale += 2.0 * p_vec(j) * (1.0 - p_vec(j));
    K_A = (Z_c * Z_c.transpose()) / scale;
    Eigen::MatrixXd D(n, m);
    for (int j = 0; j < m; ++j) {
        double p = p_vec(j);
        double het = 2.0 * p * (1.0 - p);
        for (int i = 0; i < n; ++i)
            D(i, j) = (Z(i, j) == 1.0) ? (1.0 - het) : (-het);
    }
    double d_scale = 0.0;
    for (int j = 0; j < m; ++j) {
        double p = p_vec(j);
        d_scale += 2.0 * p * (1.0 - p) * (1.0 - 2.0 * p * (1.0 - p));
    }
    K_D = (D * D.transpose()) / d_scale;
}

Eigen::VectorXd randn(int n, std::mt19937& rng) {
    std::normal_distribution<> dist(0.0, 1.0);
    Eigen::VectorXd v(n);
    for (int i = 0; i < n; ++i) v(i) = dist(rng);
    return v;
}

struct SimResult {
    double true_s2a, true_s2d, true_s2e;
    double est_s2a, est_s2d, est_s2e;
    double bias_s2a, bias_s2d, bias_s2e;
    double rel_err_s2a, rel_err_s2d, rel_err_s2e;
    double total_true, total_est;
    double logL;
    bool converged;
    int iterations;
};

SimResult run_simulation(int n, int m, double s2a, double s2d, double s2e,
                         const Eigen::MatrixXd& K_A, const Eigen::MatrixXd& K_D,
                         unsigned pheno_seed, unsigned grm_seed) {
    // Simulate phenotype
    std::mt19937 rng(pheno_seed);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_A(K_A);
    Eigen::VectorXd sqrt_D_A = es_A.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd U_A = es_A.eigenvectors();
    double sigma_A = std::sqrt(s2a);
    Eigen::VectorXd u_A = sigma_A * U_A * sqrt_D_A.asDiagonal() * randn(n, rng);

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_D(K_D);
    Eigen::VectorXd sqrt_D_D = es_D.eigenvalues().cwiseMax(0.0).cwiseSqrt();
    Eigen::MatrixXd U_D = es_D.eigenvectors();
    double sigma_D = std::sqrt(s2d);
    Eigen::VectorXd u_D = sigma_D * U_D * sqrt_D_D.asDiagonal() * randn(n, rng);

    double sigma_e = std::sqrt(s2e);
    Eigen::VectorXd e = sigma_e * randn(n, rng);

    Eigen::VectorXd y = u_A + u_D + e;
    Eigen::MatrixXf X = Eigen::MatrixXf::Ones(n, 1);

    // Run AD VCE
    cosmic::EigenVceAD::Options opts;
    opts.verbose = false;
    opts.max_em_iter = 100;
    opts.tol = 1e-4;
    cosmic::EigenVceAD vce(opts);
    vce.prepare(y, X, K_A, K_D);
    vce.runNullModel();

    SimResult res;
    res.true_s2a = s2a;
    res.true_s2d = s2d;
    res.true_s2e = s2e;
    res.est_s2a = vce.getSigma2a();
    res.est_s2d = vce.getSigma2d();
    res.est_s2e = vce.getSigma2e();
    res.logL = vce.getLogLikelihood();
    res.converged = vce.converged();
    res.iterations = vce.lastIterations();

    res.bias_s2a = res.est_s2a - res.true_s2a;
    res.bias_s2d = res.est_s2d - res.true_s2d;
    res.bias_s2e = res.est_s2e - res.true_s2e;

    res.rel_err_s2a = (res.true_s2a > 1e-10) ? std::abs(res.bias_s2a) / res.true_s2a : 0.0;
    res.rel_err_s2d = (res.true_s2d > 1e-10) ? std::abs(res.bias_s2d) / res.true_s2d : 0.0;
    res.rel_err_s2e = (res.true_s2e > 1e-10) ? std::abs(res.bias_s2e) / res.true_s2e : 0.0;

    res.total_true = res.true_s2a + res.true_s2d + res.true_s2e;
    res.total_est = res.est_s2a + res.est_s2d + res.est_s2e;

    return res;
}

void print_result(const std::string& label, const SimResult& r) {
    std::cout << std::fixed << std::setprecision(6);
    std::cout << label << "\n";
    std::cout << "  True:       s2a=" << r.true_s2a << " s2d=" << r.true_s2d << " s2e=" << r.true_s2e << " total=" << r.total_true << "\n";
    std::cout << "  Estimated:  s2a=" << r.est_s2a << " s2d=" << r.est_s2d << " s2e=" << r.est_s2e << " total=" << r.total_est << "\n";
    std::cout << "  Bias:       s2a=" << r.bias_s2a << " s2d=" << r.bias_s2d << " s2e=" << r.bias_s2e << "\n";
    std::cout << "  RelErr:     s2a=" << r.rel_err_s2a << " s2d=" << r.rel_err_s2d << " s2e=" << r.rel_err_s2e << "\n";
    std::cout << "  Converged: " << (r.converged ? "yes" : "no") << " Iter: " << r.iterations << " logL=" << r.logL << "\n\n";
}

void run_scenario(const std::string& scenario_name, int n, int m, double s2a, double s2d, double s2e, unsigned base_seed) {
    std::cout << "=== " << scenario_name << " N=" << n << " M=" << m << " ===\n";
    
    // Build GRMs once
    Eigen::MatrixXd K_A, K_D;
    buildGRMs(n, m, K_A, K_D, base_seed + 1000);
    
    // Fewer replicates for larger N
    int n_reps = (n <= 200) ? 3 : 2;
    
    // Run replicates
    std::vector<SimResult> results;
    for (int rep = 0; rep < n_reps; ++rep) {
        SimResult r = run_simulation(n, m, s2a, s2d, s2e, K_A, K_D, base_seed + rep * 100, base_seed + rep * 100);
        results.push_back(r);
    }
    
    // Aggregate
    double mean_bias_s2a = 0, mean_bias_s2d = 0, mean_bias_s2e = 0;
    double mean_rel_s2a = 0, mean_rel_s2d = 0, mean_rel_s2e = 0;
    double mean_est_s2a = 0, mean_est_s2d = 0, mean_est_s2e = 0;
    
    for (const auto& r : results) {
        mean_bias_s2a += r.bias_s2a;
        mean_bias_s2d += r.bias_s2d;
        mean_bias_s2e += r.bias_s2e;
        mean_rel_s2a += r.rel_err_s2a;
        mean_rel_s2d += r.rel_err_s2d;
        mean_rel_s2e += r.rel_err_s2e;
        mean_est_s2a += r.est_s2a;
        mean_est_s2d += r.est_s2d;
        mean_est_s2e += r.est_s2e;
    }
    mean_bias_s2a /= results.size();
    mean_bias_s2d /= results.size();
    mean_bias_s2e /= results.size();
    mean_rel_s2a /= results.size();
    mean_rel_s2d /= results.size();
    mean_rel_s2e /= results.size();
    mean_est_s2a /= results.size();
    mean_est_s2d /= results.size();
    mean_est_s2e /= results.size();
    
    std::cout << "  Mean over 5 replicates:\n";
    std::cout << "  MeanEst:    s2a=" << mean_est_s2a << " s2d=" << mean_est_s2d << " s2e=" << mean_est_s2e << "\n";
    std::cout << "  MeanBias:   s2a=" << mean_bias_s2a << " s2d=" << mean_bias_s2d << " s2e=" << mean_bias_s2e << "\n";
    std::cout << "  MeanRelErr: s2a=" << mean_rel_s2a << " s2d=" << mean_rel_s2d << " s2e=" << mean_rel_s2e << "\n\n";
}

} // anonymous namespace

int main() {
    std::cout << "=================================================================\n";
    std::cout << "AD Null Model Variance Component Recovery Benchmark\n";
    std::cout << "=================================================================\n\n";

    // Scenario definitions: (name, s2a, s2d, s2e)
    struct Scenario { std::string name; double s2a, s2d, s2e; };
    std::vector<Scenario> scenarios = {
        {"S1_zero_dom", 0.25, 0.00, 0.75},
        {"S2_low_dom", 0.30, 0.05, 0.65},
        {"S3_med_dom", 0.25, 0.15, 0.60},
        {"S4_high_dom", 0.20, 0.25, 0.55}
    };

    std::vector<int> sample_sizes = {200, 500, 1000};
    const int m = 500; // Number of SNPs for GRM (reduced)

    for (int n : sample_sizes) {
        std::cout << "\n########## N = " << n << " ##########\n\n" << std::flush;
        for (const auto& sc : scenarios) {
            std::cout << "  Running " << sc.name << "..." << std::flush;
            run_scenario(sc.name, n, m, sc.s2a, sc.s2d, sc.s2e, 12345 + n);
            std::cout << " done" << std::flush;
        }
    }

    // Summary table
    std::cout << "=================================================================\n";
    std::cout << "SUMMARY TABLE\n";
    std::cout << "=================================================================\n";
    std::cout << std::fixed << std::setprecision(4);
    std::cout << std::setw(12) << "Scenario" 
              << std::setw(8) << "N"
              << std::setw(10) << "TrueA"
              << std::setw(10) << "TrueD"
              << std::setw(10) << "TrueE"
              << std::setw(10) << "EstA"
              << std::setw(10) << "EstD"
              << std::setw(10) << "EstE"
              << std::setw(10) << "BiasA"
              << std::setw(10) << "BiasD"
              << std::setw(10) << "BiasE"
              << std::setw(10) << "RelErrA"
              << std::setw(10) << "RelErrD"
              << std::setw(10) << "RelErrE"
              << "\n";

    // Re-run with single replicate for summary table
    for (int n : sample_sizes) {
        for (const auto& sc : scenarios) {
            Eigen::MatrixXd K_A, K_D;
            buildGRMs(n, m, K_A, K_D, 12345 + n + 2000);
            SimResult r = run_simulation(n, m, sc.s2a, sc.s2d, sc.s2e, K_A, K_D, 999 + n, 999 + n);
            std::cout << std::setw(12) << sc.name
                      << std::setw(8) << n
                      << std::setw(10) << r.true_s2a
                      << std::setw(10) << r.true_s2d
                      << std::setw(10) << r.true_s2e
                      << std::setw(10) << r.est_s2a
                      << std::setw(10) << r.est_s2d
                      << std::setw(10) << r.est_s2e
                      << std::setw(10) << r.bias_s2a
                      << std::setw(10) << r.bias_s2d
                      << std::setw(10) << r.bias_s2e
                      << std::setw(10) << r.rel_err_s2a
                      << std::setw(10) << r.rel_err_s2d
                      << std::setw(10) << r.rel_err_s2e
                      << "\n";
        }
    }

    return 0;
}