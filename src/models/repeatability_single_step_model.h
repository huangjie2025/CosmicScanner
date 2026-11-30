#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>

#include "models/pedigree_relationship.h"

namespace cosmic {

struct RepeatabilitySsSample {
    std::string fid;
    std::string iid;
};

struct RepeatabilitySsRecord {
    std::string fid;
    std::string iid;
    double phenotype = 0.0;
    std::vector<double> quantitative;
    std::vector<std::string> categorical;
    double weight = 1.0;
    std::size_t source_index = 0;
};

struct RepeatabilitySsRecordIndex {
    std::size_t record_index = 0;
    std::size_t source_index = 0;
    int pedigree_index = -1;
    int pe_index = -1;
};

class RepeatabilitySsIndexMap {
public:
    void build(const std::vector<PedigreeRecord>& pedigree,
               const std::vector<RepeatabilitySsSample>& genotype_samples,
               const std::vector<RepeatabilitySsRecord>& records);

    int pedigreeIndex(const std::string& id) const;
    int genotypeIndexForPedigree(int pedigree_index) const;
    int pedigreeIndexForGenotype(int genotype_index) const;
    const std::vector<RepeatabilitySsRecordIndex>& recordMap() const { return records_; }
    const std::vector<int>& genotypeToPedigree() const { return genotype_to_pedigree_; }
    const std::vector<int>& pedigreeToGenotype() const { return pedigree_to_genotype_; }
    const std::vector<PedigreeRecord>& pedigree() const { return pedigree_; }
    int nAnimals() const { return static_cast<int>(pedigree_.size()); }
    int nGenotyped() const { return static_cast<int>(genotype_to_pedigree_.size()); }
    int nRecords() const { return static_cast<int>(records_.size()); }
    int nPeEffects() const { return static_cast<int>(pedigree_.size()); }

private:
    int resolve(const std::string& fid, const std::string& iid,
                const std::string& context) const;
    std::vector<PedigreeRecord> pedigree_;
    std::unordered_map<std::string, int> pedigree_by_id_;
    std::vector<int> genotype_to_pedigree_;
    std::vector<int> pedigree_to_genotype_;
    std::vector<RepeatabilitySsRecordIndex> records_;
};

struct RepeatabilitySsDesign {
    Eigen::VectorXd y;
    Eigen::MatrixXd x;
    Eigen::VectorXd weights;
    Eigen::MatrixXd za;
    Eigen::MatrixXd zpe;
    std::vector<std::string> column_names;
    std::vector<std::string> categorical_baselines;
    int rank = 0;
};

RepeatabilitySsDesign buildRepeatabilitySsDesign(
    const RepeatabilitySsIndexMap& index,
    const std::vector<RepeatabilitySsRecord>& records,
    const std::vector<std::string>& quantitative_names,
    const std::vector<std::string>& categorical_names,
    bool materialize_incidence = true);

struct RepeatabilitySsGenotype {
    Eigen::MatrixXd dosage_a1; // rows follow genotype_samples; NaN means missing
    std::vector<std::string> marker_ids;
    std::vector<std::string> chromosome;
    std::vector<long long> position;
    std::vector<std::string> a1;
    std::vector<std::string> a2;
};

struct RepeatabilitySsFixedVc {
    double sigma_a2 = 0.0;
    double sigma_pe2 = 0.0;
    double sigma_e2 = 0.0;
    double tuning_a = 0.0;
    double tuning_b = 0.0;
    double blend_alpha = -1.0;
};

struct RepeatabilitySsRelationships {
    Eigen::MatrixXd a;
    Eigen::MatrixXd a_inverse;
    Eigen::MatrixXd a22;
    Eigen::MatrixXd a22_inverse;
    Eigen::MatrixXd centered_genotype;
    Eigen::VectorXd frequency_a1;
    std::vector<int> retained_marker_indices;
    std::vector<std::string> retained_marker_ids;
    std::vector<std::string> retained_chromosome;
    std::vector<long long> retained_position;
    std::vector<std::string> retained_a1;
    std::vector<std::string> retained_a2;
    int input_marker_count = 0;
    int all_missing_marker_count = 0;
    int monomorphic_marker_count = 0;
    int zero_variance_marker_count = 0;
    double s_raw = 0.0;
    Eigen::MatrixXd g_raw;
    Eigen::MatrixXd g_tuned;
    Eigen::MatrixXd g_effect;
    Eigen::MatrixXd h_inverse;
    Eigen::MatrixXd h;
    double g_effect_condition_estimate = 0.0;
    double construction_seconds = 0.0;
};

RepeatabilitySsRelationships buildRepeatabilitySsRelationships(
    const RepeatabilitySsIndexMap& index,
    const RepeatabilitySsGenotype& genotype,
    const RepeatabilitySsFixedVc& parameters);

enum class RepeatabilitySsNumericStatus {
    SUCCESS,
    NUMERICALLY_SENSITIVE,
    DIAGNOSTIC_ONLY,
    FAILED
};

enum class RepeatabilitySsBenchmarkGrade {
    NONE,
    FUNCTIONAL,
    REFERENCE_PARITY,
    HIGH_PRECISION_REFERENCE
};

struct RepeatabilitySsDiagnostics {
    RepeatabilitySsNumericStatus status = RepeatabilitySsNumericStatus::FAILED;
    RepeatabilitySsBenchmarkGrade benchmark_grade = RepeatabilitySsBenchmarkGrade::NONE;
    double mme_condition_estimate = 0.0;
    double normwise_backward_error = 0.0;
    double symmetry_error = 0.0;
    double matrix_memory_mib = 0.0;
    double relationship_seconds = 0.0;
    double assembly_seconds = 0.0;
    double solve_seconds = 0.0;
    double selected_solve_seconds = 0.0;
    double backsolve_seconds = 0.0;
    double uncertainty_seconds = 0.0;
    double selected_solve_backward_error = 0.0;
    double selected_block_memory_mib = 0.0;
    int selected_rhs_batch_size = 0;
    bool pe_residual_variance_identifiable = true;
    int n_animals = 0;
    int n_genotyped = 0;
    int n_records = 0;
    int n_markers = 0;
    int mme_dimension = 0;
    double g_effect_condition_estimate = 0.0;
    std::string message;
};

struct RepeatabilitySsFit {
    Eigen::MatrixXd lhs;
    Eigen::VectorXd rhs;
    Eigen::VectorXd fixed_effects;
    Eigen::VectorXd additive_effects;
    Eigen::VectorXd pe_effects;
    Eigen::MatrixXd additive_pev_genotyped;
    Eigen::MatrixXd additive_predictor_covariance_genotyped;
    RepeatabilitySsFixedVc parameters;
    RepeatabilitySsDiagnostics diagnostics;
};

struct RepeatabilitySsUncertaintyOptions {
    int marker_block_size = 1024;
    bool materialize_full_snp_covariance = false;
    int max_full_covariance_markers = 2048;
};

struct RepeatabilitySsMarkerResults {
    Eigen::MatrixXd backsolve_operator;
    Eigen::VectorXd effect_per_a1;
    Eigen::VectorXd standardized_effect;
    Eigen::VectorXd predictor_variance;
    Eigen::VectorXd predictor_sd;
    Eigen::VectorXd prediction_error_variance;
    Eigen::VectorXd prediction_error_sd;
    Eigen::VectorXd marker_variance_contribution;
    Eigen::MatrixXd predictor_covariance;
    Eigen::MatrixXd prediction_error_covariance;
    double reconstruction_relative_error = 0.0;
    double covariance_decomposition_relative_error = 0.0;
    double backsolve_seconds = 0.0;
    double uncertainty_seconds = 0.0;
    int marker_block_size = 0;
};

struct RepeatabilitySsWindowResult {
    std::string chromosome;
    long long start = 0;
    long long end = 0;
    int n_markers = 0;
    double variance_contribution = 0.0;
    double variance_percent = 0.0;
    std::string status = "OK";
};

struct RepeatabilitySsWindowOptions {
    int marker_count = 50;
    int step = 1;
};

class RepeatabilitySingleStepModel {
public:
    RepeatabilitySingleStepModel(RepeatabilitySsIndexMap index,
                                 RepeatabilitySsDesign design,
                                 RepeatabilitySsRelationships relationships,
                                 RepeatabilitySsFixedVc parameters);
    RepeatabilitySsFit fit() const;
    RepeatabilitySsMarkerResults backsolve(
        const RepeatabilitySsFit& fit,
        const RepeatabilitySsUncertaintyOptions& options = {}) const;
    std::vector<RepeatabilitySsWindowResult> windows(
        const RepeatabilitySsMarkerResults& markers,
        const RepeatabilitySsWindowOptions& options) const;

    const RepeatabilitySsIndexMap& indexMap() const { return index_; }
    const RepeatabilitySsRelationships& relationships() const { return relationships_; }

private:
    RepeatabilitySsIndexMap index_;
    RepeatabilitySsDesign design_;
    RepeatabilitySsRelationships relationships_;
    RepeatabilitySsFixedVc parameters_;
};

const char* toString(RepeatabilitySsNumericStatus status);
const char* toString(RepeatabilitySsBenchmarkGrade grade);
RepeatabilitySsNumericStatus classifyRepeatabilitySsNumerics(
    double normwise_backward_error, double condition_estimate);

} // namespace cosmic
