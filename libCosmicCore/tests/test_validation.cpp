#include "validation.h"

#include <Eigen/Dense>
#include <cassert>
#include <string>
#include <vector>

using cosmic::AnalysisDataset;
using cosmic::GenotypeSourceMetadata;
using cosmic::GenotypeStorageFormat;
using cosmic::MetadataOnlyGenotypeSource;
using cosmic::SampleKey;
using cosmic::SampleRegistry;
using cosmic::ValidationReport;
using cosmic::ValidationSeverity;
using cosmic::ValidationStage;

namespace {

SampleKey key(const std::string& fid, const std::string& iid) {
    return SampleKey{fid, iid};
}

AnalysisDataset make_dataset(const std::vector<SampleKey>& genotype,
                             const std::vector<SampleKey>& phenotype,
                             const std::vector<double>& values,
                             std::size_t markers = 2) {
    AnalysisDataset dataset;
    dataset.setSampleRegistry(SampleRegistry::fromGenotypeOrder(genotype, phenotype));
    dataset.setPhenotypeTable(cosmic::phenotype_table_from_records(phenotype, values, {"trait"}));
    GenotypeSourceMetadata meta;
    meta.format = GenotypeStorageFormat::PlinkBed;
    meta.n_samples = genotype.size();
    meta.n_markers = markers;
    meta.sample_order = genotype;
    dataset.setGenotypeSource(std::make_shared<MetadataOnlyGenotypeSource>(std::move(meta)));
    return dataset;
}

void test_empty_report_is_pass() {
    ValidationReport report;
    assert(report.overall_status() == ValidationSeverity::Pass);
    assert(!report.has_fail());
}

void test_pass_only_is_pass() {
    ValidationReport report;
    report.pass(ValidationStage::PreRun, "SAMPLE_OK", "unit", "samples valid");
    assert(report.overall_status() == ValidationSeverity::Pass);
    assert(report.counts().passed == 1);
}

void test_warning_status() {
    ValidationReport report;
    report.warning(ValidationStage::PreRun, "IO_MISSING_PHENOTYPE", "unit", "missing phenotype");
    assert(report.overall_status() == ValidationSeverity::Warning);
    assert(report.has_warning());
}

void test_fail_status() {
    ValidationReport report;
    report.fail(ValidationStage::PreRun, "MATRIX_DIMENSION_MISMATCH", "unit", "bad matrix");
    assert(report.overall_status() == ValidationSeverity::Fail);
    assert(report.has_fail());
}

void test_fail_dominates_warning() {
    ValidationReport report;
    report.warning(ValidationStage::PreRun, "IO_MISSING_PHENOTYPE", "unit", "missing phenotype");
    report.fail(ValidationStage::PreRun, "MATRIX_DIMENSION_MISMATCH", "unit", "bad matrix");
    assert(report.overall_status() == ValidationSeverity::Fail);
    assert(report.counts().warnings == 1);
    assert(report.counts().failures == 1);
}

void test_stable_codes_and_ordering() {
    ValidationReport report;
    report.pass(ValidationStage::PreRun, "A_FIRST", "unit", "first");
    report.warning(ValidationStage::Runtime, "B_SECOND", "unit", "second");
    report.fail(ValidationStage::PostRun, "C_THIRD", "unit", "third");
    assert(report.issues()[0].code == "A_FIRST");
    assert(report.issues()[1].code == "B_SECOND");
    assert(report.issues()[2].code == "C_THIRD");
    assert(report.summary(true).find("[B_SECOND]") != std::string::npos);
}

void test_summary_counts() {
    ValidationReport report;
    report.pass(ValidationStage::PreRun, "P", "unit", "pass");
    report.warning(ValidationStage::PreRun, "W", "unit", "warn");
    report.fail(ValidationStage::PreRun, "F", "unit", "fail");
    auto counts = report.counts();
    assert(counts.passed == 1);
    assert(counts.warnings == 1);
    assert(counts.failures == 1);
}

void test_analysis_dataset_prerun_duplicate_and_missing() {
    auto dataset = make_dataset(
        {key("F1", "I1"), key("F1", "I1"), key("F2", "I2")},
        {key("F1", "I1")},
        {1.0});
    ValidationReport report;
    cosmic::validate_analysis_dataset_prerun(report, dataset, "scanner-lmm", true, true);
    assert(report.has_fail());
    assert(report.summary(false).find("[IO_DUPLICATE_SAMPLE_ID]") != std::string::npos);
    assert(report.summary(false).find("[IO_MISSING_PHENOTYPE]") != std::string::npos);
}

void test_reordered_phenotype_rows_pass() {
    auto dataset = make_dataset(
        {key("F1", "I1"), key("F2", "I2")},
        {key("F2", "I2"), key("F1", "I1")},
        {2.0, 1.0});
    ValidationReport report;
    cosmic::validate_analysis_dataset_prerun(report, dataset, "scanner-lmm", true, true);
    assert(!report.has_fail());
}

void test_empty_matched_samples_fail() {
    auto dataset = make_dataset(
        {key("F1", "I1")},
        {key("F9", "I9")},
        {1.0});
    ValidationReport report;
    cosmic::validate_analysis_dataset_prerun(report, dataset, "scanner-lmm", true, true);
    assert(report.has_fail());
    assert(report.summary(false).find("[IO_SAMPLE_MISMATCH]") != std::string::npos);
}

void test_covariate_nonfinite_fail() {
    AnalysisDataset dataset = make_dataset(
        {key("F1", "I1")},
        {key("F1", "I1")},
        {1.0});
    dataset.setSampleRegistry(SampleRegistry::fromGenotypeOrder(
        {key("F1", "I1")}, {key("F1", "I1")}, {key("F1", "I1")}));
    dataset.setCovariateTable(cosmic::covariate_table_from_numeric(
        {key("F1", "I1")}, {"c1"},
        {std::numeric_limits<double>::infinity()}));
    ValidationReport report;
    cosmic::validate_analysis_dataset_prerun(report, dataset, "scanner-lmm", true, true, true);
    assert(report.has_fail());
    assert(report.summary(false).find("[COVARIATE_NONFINITE]") != std::string::npos);
}

void test_matrix_dimension_mismatch() {
    ValidationReport report;
    cosmic::validate_matrix_dimensions(report, 3, 3, 2, "blup-gblup");
    assert(report.has_fail());
    assert(report.summary(false).find("[MATRIX_DIMENSION_MISMATCH]") != std::string::npos);
}

void test_vector_nonfinite_fail() {
    ValidationReport report;
    Eigen::VectorXd v(2);
    v << 1.0, std::numeric_limits<double>::quiet_NaN();
    cosmic::validate_eigen_vector_finite(report, v, "PREDICTION_NONFINITE", "blup-gblup");
    assert(report.has_fail());
}

void test_variance_negative_fail() {
    ValidationReport report;
    cosmic::validate_variance_components(report, {0.1, -0.2}, "blup-gblup");
    assert(report.has_fail());
    assert(report.summary(false).find("[VARIANCE_NEGATIVE]") != std::string::npos);
}

void test_invalid_probability_failures() {
    ValidationReport report;
    cosmic::validate_probability_value(report, -0.01, "ASSOC_INVALID_PVALUE", "scanner");
    cosmic::validate_probability_value(report, 1.01, "ASSOC_INVALID_PVALUE", "scanner");
    cosmic::validate_probability_value(report, std::numeric_limits<double>::quiet_NaN(),
                                       "ASSOC_INVALID_PVALUE", "scanner");
    assert(report.has_fail());
    assert(report.counts().failures == 3);
}

void test_nonfinite_scalar_failures() {
    ValidationReport report;
    cosmic::validate_finite_scalar(report, std::numeric_limits<double>::infinity(),
                                   "ASSOC_NONFINITE_BETA", "scanner");
    cosmic::validate_nonnegative_finite_scalar(report, -1.0, "ASSOC_INVALID_SE", "scanner");
    assert(report.has_fail());
    assert(report.summary(false).find("[ASSOC_NONFINITE_BETA]") != std::string::npos);
    assert(report.summary(false).find("[ASSOC_INVALID_SE]") != std::string::npos);
}

} // namespace

int main() {
    test_empty_report_is_pass();
    test_pass_only_is_pass();
    test_warning_status();
    test_fail_status();
    test_fail_dominates_warning();
    test_stable_codes_and_ordering();
    test_summary_counts();
    test_analysis_dataset_prerun_duplicate_and_missing();
    test_reordered_phenotype_rows_pass();
    test_empty_matched_samples_fail();
    test_covariate_nonfinite_fail();
    test_matrix_dimension_mismatch();
    test_vector_nonfinite_fail();
    test_variance_negative_fail();
    test_invalid_probability_failures();
    test_nonfinite_scalar_failures();
    return 0;
}
