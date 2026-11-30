#include "eigen_vce_ad.h"
#include "grm_builder.h"
#include "plink_reader.h"

#include <Eigen/Dense>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

struct PlinkFixture {
    std::filesystem::path directory;
    std::string prefix;

    PlinkFixture(const Eigen::MatrixXi& genotypes, unsigned seed) {
        const auto nonce = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        directory = std::filesystem::temp_directory_path() /
            ("cosmic_ad_vitezica_" + std::to_string(seed) + "_" + std::to_string(nonce));
        std::filesystem::create_directories(directory);
        prefix = (directory / "production_kd").string();

        std::ofstream fam(prefix + ".fam");
        require(fam.good(), "failed to create temporary FAM file");
        for (int i = 0; i < genotypes.rows(); ++i)
            fam << "F" << i + 1 << " I" << i + 1 << " 0 0 0 -9\n";

        std::ofstream bim(prefix + ".bim");
        require(bim.good(), "failed to create temporary BIM file");
        for (int j = 0; j < genotypes.cols(); ++j)
            bim << (j % 2 + 1) << " rs" << j + 1 << " 0 " << j + 1 << " A G\n";

        std::ofstream bed(prefix + ".bed", std::ios::binary);
        require(bed.good(), "failed to create temporary BED file");
        const unsigned char header[3] = {0x6c, 0x1b, 0x01};
        bed.write(reinterpret_cast<const char*>(header), 3);
        for (int j = 0; j < genotypes.cols(); ++j) {
            for (int start = 0; start < genotypes.rows(); start += 4) {
                std::uint8_t packed = 0;
                for (int k = 0; k < 4; ++k) {
                    const int i = start + k;
                    std::uint8_t code = 0x01;
                    if (i < genotypes.rows()) {
                        const int dosage = genotypes(i, j);
                        require(dosage >= 0 && dosage <= 2, "invalid hardcall dosage");
                        code = dosage == 0 ? 0x03 : (dosage == 1 ? 0x02 : 0x00);
                    }
                    packed |= static_cast<std::uint8_t>(code << (2 * k));
                }
                bed.write(reinterpret_cast<const char*>(&packed), 1);
            }
        }
        require(bed.good(), "failed while writing temporary BED file");
    }

    ~PlinkFixture() {
        std::error_code error;
        std::filesystem::remove_all(directory, error);
    }
};

Eigen::MatrixXi simulateGenotypes(int n, int marker_count, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> frequency(0.10, 0.50);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    Eigen::MatrixXi genotypes(n, marker_count);

    for (int j = 0; j < marker_count; ++j) {
        const double p = frequency(rng);
        const double q2 = (1.0 - p) * (1.0 - p);
        const double het_limit = q2 + 2.0 * p * (1.0 - p);
        for (int i = 0; i < n; ++i) {
            const double u = uniform(rng);
            genotypes(i, j) = u < q2 ? 0 : (u < het_limit ? 1 : 2);
        }
    }
    return genotypes;
}

Eigen::MatrixXd buildAdditiveGrm(const Eigen::MatrixXi& genotypes) {
    Eigen::MatrixXd centered = genotypes.cast<double>();
    double denominator = 0.0;
    for (int j = 0; j < genotypes.cols(); ++j) {
        const double p = genotypes.col(j).cast<double>().mean() / 2.0;
        centered.col(j).array() -= 2.0 * p;
        denominator += 2.0 * p * (1.0 - p);
    }
    require(denominator > 0.0, "additive GRM denominator is zero");
    return centered * centered.transpose() / denominator;
}

Eigen::MatrixXd buildReferenceVitezicaGrm(const Eigen::MatrixXi& genotypes) {
    Eigen::MatrixXd dominance(genotypes.rows(), genotypes.cols());
    double denominator = 0.0;
    for (int j = 0; j < genotypes.cols(); ++j) {
        const double p = genotypes.col(j).cast<double>().mean() / 2.0;
        const double q = 1.0 - p;
        denominator += 4.0 * p * p * q * q;
        for (int i = 0; i < genotypes.rows(); ++i) {
            const int dosage = genotypes(i, j);
            dominance(i, j) = dosage == 2 ? -2.0 * q * q
                                : (dosage == 1 ? 2.0 * p * q : -2.0 * p * p);
        }
    }
    require(denominator > 0.0, "dominance GRM denominator is zero");
    return dominance * dominance.transpose() / denominator;
}

Eigen::VectorXd randn(int n, std::mt19937& rng) {
    std::normal_distribution<double> normal(0.0, 1.0);
    Eigen::VectorXd values(n);
    for (int i = 0; i < n; ++i) values[i] = normal(rng);
    return values;
}

struct CovarianceRoot {
    Eigen::MatrixXd eigenvectors;
    Eigen::VectorXd sqrt_eigenvalues;
};

CovarianceRoot covarianceRoot(const Eigen::MatrixXd& matrix) {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(matrix);
    require(solver.info() == Eigen::Success, "covariance eigendecomposition failed");
    return {solver.eigenvectors(), solver.eigenvalues().cwiseMax(0.0).cwiseSqrt()};
}

Eigen::VectorXd drawEffect(const CovarianceRoot& root, double variance, std::mt19937& rng) {
    if (variance == 0.0) return Eigen::VectorXd::Zero(root.sqrt_eigenvalues.size());
    return std::sqrt(variance) * root.eigenvectors *
        root.sqrt_eigenvalues.asDiagonal() * randn(root.sqrt_eigenvalues.size(), rng);
}

struct RecoverySummary {
    double true_d = 0.0;
    double mean_a = 0.0;
    double mean_d = 0.0;
    double mean_e = 0.0;
    double min_d = std::numeric_limits<double>::infinity();
    double max_d = -std::numeric_limits<double>::infinity();
};

RecoverySummary runScenario(const Eigen::MatrixXd& K_A,
                            const Eigen::MatrixXd& K_D,
                            const CovarianceRoot& root_a,
                            const CovarianceRoot& root_d,
                            double sigma2_d,
                            int replicates,
                            unsigned seed) {
    constexpr double sigma2_a = 0.25;
    const double sigma2_e = 0.75 - sigma2_d;
    require(sigma2_e > 0.0, "residual variance must be positive");

    RecoverySummary summary;
    summary.true_d = sigma2_d;
    Eigen::MatrixXf X = Eigen::MatrixXf::Ones(K_A.rows(), 1);

    for (int replicate = 0; replicate < replicates; ++replicate) {
        std::mt19937 rng(seed + static_cast<unsigned>(replicate * 7919));
        Eigen::VectorXd y = drawEffect(root_a, sigma2_a, rng) +
            drawEffect(root_d, sigma2_d, rng) + std::sqrt(sigma2_e) * randn(K_A.rows(), rng);

        cosmic::EigenVceAD::Options options;
        options.verbose = false;
        options.max_em_iter = 100;
        options.tol = 1e-4;
        cosmic::EigenVceAD vce(options);
        vce.prepare(y, X, K_A, K_D);
        vce.runNullModel();

        require(vce.converged(), "AD null model did not report convergence");
        require(std::isfinite(vce.getSigma2d()), "estimated dominance variance is not finite");
        summary.mean_a += vce.getSigma2a();
        summary.mean_d += vce.getSigma2d();
        summary.mean_e += vce.getSigma2e();
        summary.min_d = std::min(summary.min_d, vce.getSigma2d());
        summary.max_d = std::max(summary.max_d, vce.getSigma2d());
    }

    summary.mean_a /= replicates;
    summary.mean_d /= replicates;
    summary.mean_e /= replicates;
    return summary;
}

} // namespace

int main() {
    setenv("MKL_NUM_THREADS", "1", 1);
    setenv("OMP_NUM_THREADS", "1", 1);
    setenv("OPENBLAS_NUM_THREADS", "1", 1);

    const int n = [](int fallback) -> int {
        const char* env = std::getenv("AD_KD_N");
        return env ? std::atoi(env) : fallback;
    }(1000);
    const int marker_count = [](int fallback) -> int {
        const char* env = std::getenv("AD_KD_M");
        return env ? std::atoi(env) : fallback;
    }(1200);
    const int replicates = [](int fallback) -> int {
        const char* env = std::getenv("AD_KD_REPS");
        return env ? std::atoi(env) : fallback;
    }(2);
    constexpr unsigned genotype_seed = 20260923;

    const Eigen::MatrixXi genotypes = simulateGenotypes(n, marker_count, genotype_seed);
    const Eigen::MatrixXd K_A = buildAdditiveGrm(genotypes);
    const Eigen::MatrixXd K_D_reference = buildReferenceVitezicaGrm(genotypes);

    Eigen::MatrixXd K_D;
    double production_denominator = 0.0;
    {
        PlinkFixture fixture(genotypes, genotype_seed);
        cosmic::PlinkReader reader;
        reader.load(fixture.prefix);

        cosmic::GrmBuilder::Options options;
        options.algorithm = 4;
        options.thread_num = 1;
        options.block_size = 256;
        options.min_maf = 0.0f;
        options.min_hwe = 0.0f;
        options.sparse = false;
        cosmic::GrmBuilder builder(options);
        builder.compute(reader);

        require(builder.getTotalSnps() == marker_count, "production GrmBuilder filtered benchmark markers");
        K_D = builder.getGrm();
        production_denominator = builder.getSum2pq();
    }

    const double kd_max_abs_diff = (K_D - K_D_reference).cwiseAbs().maxCoeff();
    require(kd_max_abs_diff < 2e-6,
            "production K_D differs from independent Vitezica reference: max abs diff=" +
            std::to_string(kd_max_abs_diff));

    const CovarianceRoot root_a = covarianceRoot(K_A);
    const CovarianceRoot root_d = covarianceRoot(K_D);
    const std::vector<double> dominance_variances = {0.0, 0.05, 0.15, 0.25};

    std::cout << "Production Vitezica K_D recovery benchmark\n"
              << "N=" << n << " M=" << marker_count << " replicates=" << replicates << "\n"
              << "GrmBuilder algorithm=4 denominator=" << std::setprecision(12)
              << production_denominator << " max_reference_diff=" << kd_max_abs_diff << "\n\n"
              << "true_D\tmean_est_A\tmean_est_D\tmean_est_E\tmin_est_D\tmax_est_D\tabs_error_D\n";

    bool all_passed = true;
    for (std::size_t scenario = 0; scenario < dominance_variances.size(); ++scenario) {
        const RecoverySummary result = runScenario(
            K_A, K_D, root_a, root_d, dominance_variances[scenario], replicates,
            70001U + static_cast<unsigned>(scenario * 10000));
        const double absolute_error = std::abs(result.mean_d - result.true_d);
        std::cout << std::fixed << std::setprecision(6)
                  << result.true_d << '\t' << result.mean_a << '\t' << result.mean_d << '\t'
                  << result.mean_e << '\t' << result.min_d << '\t' << result.max_d << '\t'
                  << absolute_error << std::endl;

        const double tolerance = result.true_d == 0.0 ? 0.05 : std::max(0.05, 0.5 * result.true_d);
        if (absolute_error > tolerance)
            all_passed = false;
    }

    std::cout << "\nRESULT: " << (all_passed ? "PASS" : "FAIL") << std::endl;
    if (!all_passed) return 1;

    std::cout << "PASS: production algorithm=4 K_D and sigma_D recovery validated.\n";
    return 0;
}
