#pragma once

#include "ad_spectral_backend.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace cosmic::detail {

class DominanceSpectralProfile {
public:
    struct Trial {
        double logdet;
        double quad;
        double likelihood;
        double margin;
    };

    static std::optional<DominanceSpectralProfile> prepare(
        const Eigen::VectorXd& additive, const Eigen::MatrixXd& kernel,
        const Eigen::VectorXd& phenotype, double residual_ratio) {
        const Eigen::Index n = additive.size();
        if (n <= 0 || kernel.rows() != n || kernel.cols() != n || phenotype.size() != n ||
            !(residual_ratio > 0.0) || !std::isfinite(residual_ratio) ||
            !additive.allFinite() || additive.minCoeff() < 0.0 || !phenotype.allFinite()) {
            return std::nullopt;
        }
        const Eigen::VectorXd r = additive.array() + residual_ratio;
        if (!r.allFinite() || !(r.minCoeff() > 0.0)) return std::nullopt;
        const Eigen::VectorXd inv_sqrt = r.array().sqrt().inverse();
        const Eigen::VectorXd y = inv_sqrt.cwiseProduct(phenotype);
        if (!y.allFinite()) return std::nullopt;

        // Match the lower-triangle contract of the original eigensolver.
        Eigen::MatrixXd whitened = kernel.selfadjointView<Eigen::Lower>();
        const double kernel_norm = whitened.cwiseAbs().rowwise().sum().maxCoeff();
        for (Eigen::Index j = 0; j < n; ++j) {
            for (Eigen::Index i = j; i < n; ++i) {
                whitened(i, j) = (whitened(i, j) * inv_sqrt[i]) * inv_sqrt[j];
                whitened(j, i) = whitened(i, j);
            }
        }
        if (!whitened.allFinite() || !std::isfinite(kernel_norm)) return std::nullopt;

        DominanceSpectralProfile profile;
        Eigen::MatrixXd q;
        dominance_eigen(whitened, profile.mu_, q);
        if (!profile.mu_.allFinite() || !q.allFinite()) return std::nullopt;

        const double columns = static_cast<double>(n);
        const double rounding = (columns + 8.0) * epsilon;
        if (!(rounding < 0.01)) return std::nullopt;
        const double gamma = rounding / (1.0 - rounding);
        const double whitened_norm = whitened.norm();
        const double envelope =
            (q.colwise().squaredNorm().transpose().array() * profile.mu_.cwiseAbs().array()).sum();
        {
            const Eigen::MatrixXd scaled = q * profile.mu_.asDiagonal();
            whitened.noalias() -= scaled * q.transpose();
        }
        const double reconstruction = whitened.norm();
        whitened.noalias() = q.transpose() * q;
        whitened.diagonal().array() -= 1.0;
        const double orthogonality = whitened.norm() + gamma * columns;
        if (!(orthogonality < 0.01)) return std::nullopt;
        const double polar_distance = orthogonality / (1.0 + std::sqrt(1.0 - orthogonality));
        const double eigen_norm = profile.mu_.cwiseAbs().maxCoeff();
        const Eigen::VectorXd logs = r.array().log();
        profile.matrix_error_ = reconstruction + gamma * envelope + 16.0 * epsilon * whitened_norm +
                                2.0 * orthogonality * eigen_norm;
        profile.rhs_error_ = (polar_distance + gamma * std::sqrt(columns) + 16.0 * epsilon) * y.norm();
        profile.legacy_rhs_error_ = 16.0 * gamma * std::sqrt(columns) * phenotype.norm();
        profile.r_min_ = r.minCoeff();
        profile.r_max_ = r.maxCoeff();
        profile.kernel_norm_ = kernel_norm;
        profile.eigen_norm_ = eigen_norm;
        profile.gamma_ = gamma;
        profile.log_r_ = logs.sum();
        profile.abs_log_r_ = logs.cwiseAbs().sum();
        profile.uy_ = q.transpose() * y;
        if (!profile.uy_.allFinite() || !std::isfinite(profile.matrix_error_) ||
            !std::isfinite(profile.rhs_error_) || !std::isfinite(profile.legacy_rhs_error_) ||
            !std::isfinite(profile.abs_log_r_)) return std::nullopt;
        return profile;
    }

    std::optional<Trial> evaluate(double dominance_ratio) const {
        if (!(dominance_ratio > 0.0) || !std::isfinite(dominance_ratio)) return std::nullopt;
        double minimum = std::numeric_limits<double>::infinity();
        double quad = 0.0, log_w = 0.0, abs_log_w = 0.0;
        for (Eigen::Index j = 0; j < mu_.size(); ++j) {
            const double w = 1.0 + dominance_ratio * mu_[j];
            if (!(w > 0.0) || !std::isfinite(w)) return std::nullopt;
            minimum = std::min(minimum, w);
            quad += uy_[j] * uy_[j] / w;
            const double term = std::log(w);
            log_w += term;
            abs_log_w += std::abs(term);
        }

        // Include ordinary covariance formation and a backend error allowance.
        // Whitening scales this perturbation by at most 1 / min(R).
        const double direct_error = 16.0 * gamma_ *
                                     (r_max_ + dominance_ratio * kernel_norm_) / r_min_;
        const double w_error = dominance_ratio * matrix_error_ +
            4.0 * epsilon * (1.0 + dominance_ratio * eigen_norm_) + direct_error;
        const double rho = w_error / minimum;
        const double covariance_lower = r_min_ * (minimum - w_error);
        if (!(rho <= 1e-8) || !(covariance_lower > 1e-20) || !std::isfinite(covariance_lower) ||
            !(quad > std::numeric_limits<double>::min()) || !std::isfinite(quad)) return std::nullopt;

        const double rhs = rhs_error_ / std::sqrt(minimum) +
                           legacy_rhs_error_ / std::sqrt(covariance_lower);
        const double tau = rhs / std::sqrt(quad);
        if (!(tau < 0.01)) return std::nullopt;
        const double lower_quad = (1.0 - tau) * (1.0 - tau) / (1.0 + rho) - 4.0 * gamma_;
        const double upper_quad = (1.0 + tau) * (1.0 + tau) / (1.0 - rho) + 4.0 * gamma_;
        if (!(lower_quad > 0.0 && lower_quad <= 1.0 && upper_quad >= 1.0)) return std::nullopt;
        const double relative_quad = std::max(-std::log(lower_quad), std::log(upper_quad));
        if (!(relative_quad <= 1e-8)) return std::nullopt;

        const double n = static_cast<double>(mu_.size());
        const double logdet = log_r_ + log_w;
        const double likelihood = -0.5 * (logdet + n * std::log(quad / n) + n);
        const double logdet_error = -n * std::log1p(-rho) +
                                    4.0 * gamma_ * (1.0 + abs_log_r_ + abs_log_w);
        const double margin = 0.5 * (logdet_error + n * relative_quad) +
                              4.0 * gamma_ * (1.0 + std::abs(likelihood));
        if (!std::isfinite(likelihood) || !std::isfinite(margin)) return std::nullopt;
        return Trial{logdet, quad, likelihood, margin};
    }

private:
    DominanceSpectralProfile() = default;
    static constexpr double epsilon = std::numeric_limits<double>::epsilon();
    Eigen::VectorXd mu_, uy_;
    double matrix_error_, rhs_error_, legacy_rhs_error_, r_min_, r_max_, kernel_norm_,
           eigen_norm_, gamma_, log_r_, abs_log_r_;
};

} // namespace cosmic::detail
