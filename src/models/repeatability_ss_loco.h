#pragma once

#include <Eigen/Dense>
#include <string>
#include <vector>

#include "models/repeatability_single_step_model.h"

namespace cosmic {

struct RepeatabilitySsLocoPartition {
    std::string excluded_chromosome;
    RepeatabilitySsFixedVc parameters;
    std::vector<int> included_input_markers;
    std::vector<int> excluded_input_markers;
    RepeatabilitySsRelationships relationships;
    double construction_seconds = 0.0;
};

struct RepeatabilitySsLocoBacksolveResult {
    std::string method = "EXPERIMENTAL_CROSS_CHROMOSOME_PROJECTION";
    std::vector<int> input_marker_indices;
    Eigen::VectorXd frequency_a1;
    Eigen::MatrixXd centered_genotype;
    double target_s_raw = 0.0;
    Eigen::VectorXd effect_per_a1;
    Eigen::VectorXd prediction_error_variance;
    Eigen::VectorXd predictor_variance;
    double reconstruction_relative_error = 0.0;
};

std::vector<std::string> repeatabilitySsChromosomes(
    const RepeatabilitySsGenotype& genotype);

RepeatabilitySsLocoPartition buildRepeatabilitySsLocoPartition(
    const RepeatabilitySsIndexMap& index,
    const RepeatabilitySsGenotype& genotype,
    const RepeatabilitySsFixedVc& parameters,
    const std::string& excluded_chromosome);

RepeatabilitySsLocoBacksolveResult backsolveRepeatabilitySsLocoTarget(
    const RepeatabilitySsIndexMap& index,
    const RepeatabilitySsGenotype& genotype,
    const RepeatabilitySsLocoPartition& partition,
    const Eigen::VectorXd& additive_effects_full_pedigree,
    const Eigen::MatrixXd& additive_pev_genotyped);

} // namespace cosmic
