#pragma once

#include "models/repeatability_ss_loco.h"
#include <limits>
#include <stdexcept>

namespace cosmic {

struct RepeatabilitySsConditionalMarker {
    double score, information, effect, variance;
    bool estimable;
};

// Dense fixed-VC prototype. The caller supplies the marker design explicitly,
// including its missing-genotype policy, in phenotype record order.
class RepeatabilitySsConditional {
public:
    RepeatabilitySsConditional(const RepeatabilitySsIndexMap& index,
                              const RepeatabilitySsDesign& design,
                              const RepeatabilitySsLocoPartition& partition)
        : RepeatabilitySsConditional(covariance(index, design, partition), design.x) {}

    RepeatabilitySsConditional(const Eigen::MatrixXd& covariance,
                              const Eigen::MatrixXd& fixed) {
        if (covariance.rows() != covariance.cols() || fixed.rows() != covariance.rows() ||
            fixed.cols() >= fixed.rows() || !fixed.allFinite() || !covariance.allFinite())
            throw std::invalid_argument("Invalid conditional GLS design or covariance");
        factor_.compute(covariance);
        if (factor_.info() != Eigen::Success)
            throw std::invalid_argument("Conditional covariance is not SPD");
        Eigen::MatrixXd whitened = factor_.matrixL().solve(fixed);
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(whitened);
        if (qr.rank() != fixed.cols())
            throw std::invalid_argument("Conditional fixed effects are rank deficient");
        basis_ = qr.householderQ() * Eigen::MatrixXd::Identity(fixed.rows(), fixed.cols());
    }

    Eigen::MatrixXd applyBlock(const Eigen::MatrixXd& rhs) const {
        return factor_.matrixU().solve(residualize(rhs));
    }

    Eigen::VectorXd apply(const Eigen::VectorXd& rhs) const {
        return applyBlock(rhs).col(0);
    }

    std::vector<RepeatabilitySsConditionalMarker> scan(
        const Eigen::VectorXd& phenotype, const Eigen::MatrixXd& markers) const {
        const Eigen::VectorXd y = residualize(phenotype).col(0);
        const Eigen::MatrixXd z = residualize(markers);
        const Eigen::MatrixXd whitened = factor_.matrixL().solve(markers);
        std::vector<RepeatabilitySsConditionalMarker> result;
        for (Eigen::Index j = 0; j < z.cols(); ++j) {
            const double u = z.col(j).dot(y), info = z.col(j).squaredNorm();
            const bool valid = info > 1e-24 * whitened.col(j).squaredNorm() && info > 0;
            const double missing = std::numeric_limits<double>::quiet_NaN();
            result.push_back({u, info, valid ? u / info : missing,
                              valid ? 1 / info : missing, valid});
        }
        return result;
    }

    static Eigen::MatrixXd covariance(const RepeatabilitySsIndexMap& index,
                                       const RepeatabilitySsDesign& design,
                                       const RepeatabilitySsLocoPartition& partition) {
        const auto& vc = partition.parameters;
        const auto& h = partition.relationships.h;
        const auto& records = index.recordMap();
        const int n = index.nRecords();
        if (h.rows() != index.nAnimals() || h.cols() != h.rows() ||
            design.weights.size() != n || !(design.weights.array() > 0).all() ||
            !design.weights.allFinite())
            throw std::invalid_argument("Invalid LOCO relationship or weights");
        Eigen::MatrixXd v(n, n);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j)
                v(i,j) = vc.sigma_a2 * h(records[i].pedigree_index, records[j].pedigree_index)
                       + vc.sigma_pe2 * (records[i].pe_index == records[j].pe_index);
            v(i,i) += vc.sigma_e2 / design.weights(i);
        }
        return v;
    }

private:
    Eigen::MatrixXd residualize(const Eigen::MatrixXd& rhs) const {
        if (rhs.rows() != basis_.rows() || !rhs.allFinite())
            throw std::invalid_argument("Invalid conditional GLS right hand side");
        const Eigen::MatrixXd z = factor_.matrixL().solve(rhs);
        return z - basis_ * (basis_.transpose() * z);
    }

    Eigen::LLT<Eigen::MatrixXd> factor_;
    Eigen::MatrixXd basis_;
};

} // namespace cosmic
