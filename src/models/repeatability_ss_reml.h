#pragma once

#include <Eigen/Dense>
#include <limits>
#include <string>
#include <vector>

#include "models/repeatability_single_step_model.h"

namespace cosmic {

struct RepeatabilitySsRemlParameters {
    double sigma_a2 = 0.0;
    double sigma_pe2 = 0.0;
    double sigma_e2 = 0.0;
};

enum class RepeatabilitySsRemlStatus {
    CONVERGED,
    BOUNDARY_CONVERGED,
    BOUNDARY_UNRESOLVED,
    MAX_ITERATIONS,
    NOT_IDENTIFIABLE,
    NUMERICAL_FAILURE
};

struct RepeatabilitySsRemlEvaluation {
    double restricted_log_likelihood = 0.0;
    Eigen::Vector3d score = Eigen::Vector3d::Zero();
    Eigen::Matrix3d average_information = Eigen::Matrix3d::Zero();
    Eigen::VectorXd py;
    double v_condition_estimate = 0.0;
    double ai_condition_estimate = 0.0;
};

struct RepeatabilitySsRemlIteration {
    int iteration = 0;
    RepeatabilitySsRemlParameters parameters;
    double restricted_log_likelihood = 0.0;
    Eigen::Vector3d score = Eigen::Vector3d::Zero();
    Eigen::Vector3d proposed_step = Eigen::Vector3d::Zero();
    double accepted_step_scale = 0.0;
};

struct RepeatabilitySsRemlOptions {
    int max_iterations = 100;
    int max_step_halvings = 24;
    double parameter_tolerance = 1e-7;
    double score_tolerance = 1e-6;
    double likelihood_tolerance = 1e-10;
    double minimum_variance = 1e-10;
    double maximum_ai_condition = 1e12;
};

struct RepeatabilitySsRemlResult {
    RepeatabilitySsRemlStatus status = RepeatabilitySsRemlStatus::NUMERICAL_FAILURE;
    bool converged = false;
    bool boundary = false;
    int iterations = 0;
    RepeatabilitySsRemlParameters parameters;
    RepeatabilitySsRemlEvaluation final_evaluation;
    Eigen::Vector3d parameter_se = Eigen::Vector3d::Constant(
        std::numeric_limits<double>::quiet_NaN());
    std::vector<RepeatabilitySsRemlIteration> trajectory;
    double runtime_seconds = 0.0;
    std::string message;
};

class RepeatabilitySsRemlOptimizer {
public:
    RepeatabilitySsRemlOptimizer(const RepeatabilitySsIndexMap& index,
                                 const RepeatabilitySsDesign& design,
                                 const RepeatabilitySsRelationships& relationships,
                                 RepeatabilitySsRemlOptions options = {});

    RepeatabilitySsRemlEvaluation evaluate(
        const RepeatabilitySsRemlParameters& parameters) const;
    RepeatabilitySsRemlResult optimize(
        const RepeatabilitySsRemlParameters& initial) const;

    int covarianceDerivativeRank() const;

    const Eigen::MatrixXd& derivativeAdditive() const { return derivative_a_; }
    const Eigen::MatrixXd& derivativePe() const { return derivative_pe_; }
    const Eigen::MatrixXd& derivativeResidual() const { return derivative_e_; }

private:
    static Eigen::Vector3d vectorize(const RepeatabilitySsRemlParameters& p);
    static RepeatabilitySsRemlParameters parameters(const Eigen::Vector3d& p);


    const RepeatabilitySsIndexMap* index_ = nullptr;
    const RepeatabilitySsDesign* design_ = nullptr;
    RepeatabilitySsRemlOptions options_;
    Eigen::MatrixXd derivative_a_;
    Eigen::MatrixXd derivative_pe_;
    Eigen::MatrixXd derivative_e_;
};

// Shared legacy full-record refinement on the single-step relationships.
RepeatabilitySsRemlResult fitRepeatabilitySsReml(
    const RepeatabilitySsIndexMap& index, const RepeatabilitySsDesign& design,
    const RepeatabilitySsRelationships& relationships, const RepeatabilitySsRemlParameters& initial,
    const RepeatabilitySsRemlOptions& options);

const char* toString(RepeatabilitySsRemlStatus status);

} // namespace cosmic
