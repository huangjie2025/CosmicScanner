#include "analysis_dataset.h"
#include "analysis_dataset_adapters.h"

#include <cassert>
#include <filesystem>
#include <iostream>
#include <limits>

using cosmic::AnalysisDataset;
using cosmic::CovariateTable;
using cosmic::GenotypeSourceCapabilities;
using cosmic::GenotypeSourceMetadata;
using cosmic::GenotypeStorageFormat;
using cosmic::MarkerMetadata;
using cosmic::MetadataOnlyGenotypeSource;
using cosmic::ObservationRecord;
using cosmic::ObservationTable;
using cosmic::PhenotypeTable;
using cosmic::SampleKey;
using cosmic::SampleRegistry;

namespace {

SampleKey key(const std::string& fid, const std::string& iid) {
    return SampleKey{fid, iid};
}

std::string first_existing_prefix(const std::vector<std::string>& prefixes) {
    for (const auto& prefix : prefixes) {
        if (std::filesystem::exists(prefix + ".bed") ||
            std::filesystem::exists(prefix + ".pgen") ||
            std::filesystem::exists(prefix + ".bgen")) {
            return prefix;
        }
    }
    return "";
}

std::filesystem::path source_root() {
    return std::filesystem::path(__FILE__).parent_path().parent_path();
}

void test_sample_registry_preserves_genotype_order() {
    std::vector<SampleKey> genotype{key("F2", "I2"), key("F1", "I1"), key("F3", "I3")};
    auto registry = SampleRegistry::fromGenotypeOrder(genotype);
    assert(registry.size() == 3);
    assert(registry.samples()[0].key == genotype[0]);
    assert(registry.samples()[1].key == genotype[1]);
    assert(registry.samples()[2].genotype_index == 2);
}

void test_phenotype_rows_explicit_mapping() {
    std::vector<SampleKey> genotype{key("F1", "I1"), key("F2", "I2"), key("F3", "I3")};
    std::vector<SampleKey> phenotype{key("F3", "I3"), key("F1", "I1")};
    auto registry = SampleRegistry::fromGenotypeOrder(genotype, phenotype);
    assert(registry.samples()[0].phenotype_row_index == 1);
    assert(registry.samples()[1].phenotype_row_index == cosmic::kAnalysisNpos);
    assert(registry.samples()[2].phenotype_row_index == 0);
    assert(registry.diagnostics().matched_phenotypes == 2);
    assert(registry.diagnostics().genotype_without_phenotype == 1);
}

void test_unmatched_ids_diagnostics() {
    std::vector<SampleKey> genotype{key("F1", "I1"), key("F2", "I2")};
    std::vector<SampleKey> phenotype{key("F2", "I2"), key("F4", "I4")};
    auto registry = SampleRegistry::fromGenotypeOrder(genotype, phenotype);
    assert(registry.diagnostics().matched_phenotypes == 1);
    assert(registry.diagnostics().genotype_without_phenotype == 1);
    assert(registry.diagnostics().phenotype_without_genotype == 1);
}

void test_multi_trait_phenotype_dimensions() {
    PhenotypeTable table = cosmic::phenotype_table_from_records(
        {key("F1", "I1"), key("F2", "I2")},
        {1.0, 2.0, 3.0, 4.0},
        {"TraitA", "TraitB"});
    assert(table.rows() == 2);
    assert(table.traits() == 2);
    assert(table.value(1, 0) == 3.0);
    assert(!table.missing(1, 1));
}

void test_repeated_observations_can_coexist() {
    ObservationRecord a;
    a.sample = key("F1", "I1");
    a.observation_index = 0;
    a.has_time = true;
    a.time = 1.0;
    a.trait_values = {10.0};
    a.missing_mask = {false};

    ObservationRecord b = a;
    b.observation_index = 1;
    b.time = 2.0;
    b.trait_values = {11.0};

    ObservationTable table;
    table.trait_names = {"milk"};
    table.observations = {a, b};
    assert(table.observations.size() == 2);
    assert(table.observations[0].sample == table.observations[1].sample);
    assert(table.observations[1].time == 2.0);
}

void test_covariate_alignment_mapping() {
    std::vector<SampleKey> genotype{key("F1", "I1"), key("F2", "I2"), key("F3", "I3")};
    std::vector<SampleKey> covariate{key("F3", "I3"), key("F1", "I1")};
    auto registry = SampleRegistry::fromGenotypeOrder(genotype, {}, covariate);
    assert(registry.samples()[0].covariate_row_index == 1);
    assert(registry.samples()[1].covariate_row_index == cosmic::kAnalysisNpos);
    assert(registry.samples()[2].covariate_row_index == 0);
    assert(registry.diagnostics().matched_covariates == 2);
}

void test_phenotype_values_in_analysis_order() {
    std::vector<SampleKey> genotype{key("F1", "I1"), key("F2", "I2"), key("F3", "I3")};
    std::vector<SampleKey> phenotype_rows{key("F3", "I3"), key("F1", "I1"), key("F2", "I2")};
    AnalysisDataset dataset;
    dataset.setSampleRegistry(SampleRegistry::fromGenotypeOrder(genotype, phenotype_rows));
    dataset.setPhenotypeTable(cosmic::phenotype_table_from_records(
        phenotype_rows, {30.0, 10.0, 20.0}, {"trait"}));

    auto values = cosmic::phenotype_values_in_analysis_order(dataset);
    assert(values.size() == 3);
    assert(values[0] == 10.0);
    assert(values[1] == 20.0);
    assert(values[2] == 30.0);
}

void test_covariate_values_in_analysis_order() {
    std::vector<SampleKey> genotype{key("F1", "I1"), key("F2", "I2"), key("F3", "I3")};
    std::vector<SampleKey> covariate_rows{key("F3", "I3"), key("F1", "I1"), key("F2", "I2")};
    AnalysisDataset dataset;
    dataset.setSampleRegistry(SampleRegistry::fromGenotypeOrder(genotype, {}, covariate_rows));
    dataset.setCovariateTable(cosmic::covariate_table_from_numeric(
        covariate_rows, {"c1", "c2"},
        {30.0, 31.0, 10.0, 11.0, 20.0, 21.0}));

    std::size_t cols = 0;
    auto values = cosmic::covariate_values_in_analysis_order(dataset, &cols);
    assert(cols == 2);
    assert(values.size() == 6);
    assert(values[0] == 10.0);
    assert(values[1] == 11.0);
    assert(values[2] == 20.0);
    assert(values[3] == 21.0);
    assert(values[4] == 30.0);
    assert(values[5] == 31.0);
}

void test_genotype_source_metadata_only() {
    GenotypeSourceMetadata meta;
    meta.format = GenotypeStorageFormat::PlinkBed;
    meta.n_samples = 2;
    meta.n_markers = 3;
    meta.sample_order = {key("F1", "I1"), key("F2", "I2")};
    meta.markers = {MarkerMetadata{"1", "rs1", "A", "G", 10},
                    MarkerMetadata{"1", "rs2", "C", "T", 20},
                    MarkerMetadata{"2", "rs3", "G", "A", 30}};
    meta.capabilities.supports_streaming = true;
    meta.capabilities.materializes_full_matrix = false;

    auto source = std::make_shared<MetadataOnlyGenotypeSource>(meta);
    AnalysisDataset dataset;
    dataset.setGenotypeSource(source);
    dataset.setSampleRegistry(SampleRegistry::fromGenotypeOrder(meta.sample_order));
    assert(dataset.genotype()->metadata().n_markers == 3);
    assert(!dataset.genotype()->metadata().capabilities.materializes_full_matrix);
}

void test_bed_adapter_preserves_metadata_shape() {
    const std::string prefix = first_existing_prefix({
        (source_root().parent_path() / "CosmicScanner-upload/examples/test_data").string(),
        (source_root().parent_path() / "CosmicBLUP/tests/fixtures/toy_plink/toy").string(),
        (source_root().parent_path() / "CosmicScanner/tests/data/gemma_accuracy/gemma_accuracy").string()});
    if (prefix.empty()) return;
    cosmic::PlinkReader reader;
    reader.load(prefix);
    auto source = cosmic::make_plink_bed_genotype_source(reader, prefix);
    assert(source->metadata().format == GenotypeStorageFormat::PlinkBed);
    assert(source->metadata().n_samples == reader.getNumSamples());
    assert(source->metadata().n_markers == reader.getNumSnps());
    assert(source->metadata().sample_order.size() == reader.getFamInfo().size());
    assert(source->metadata().markers.size() == reader.getBimInfo().size());
    assert(!source->metadata().capabilities.materializes_full_matrix);
}

void test_pgen_adapter_preserves_metadata_shape() {
    const std::string prefix = first_existing_prefix({
        (source_root().parent_path() / "CosmicScanner-upload/examples/test_data").string(),
        (source_root().parent_path() / "CosmicScanner/tests/results/eb_format_consistency/pgen/ebfmt").string(),
        (source_root().parent_path() / "CosmicScanner/results/cfw_mouse_benchmark/scaled_harmonized/dryad_dosage/pgen").string()});
    if (prefix.empty()) return;
    cosmic::PgenReader reader;
    reader.open(prefix + ".pgen");
    auto source = cosmic::make_plink_pgen_genotype_source(reader, prefix);
    assert(source->metadata().format == GenotypeStorageFormat::PlinkPgen);
    assert(source->metadata().n_samples == reader.getNumSamples());
    assert(source->metadata().n_markers == reader.getNumVariants());
    assert(source->metadata().sample_order.size() == reader.getSampleIds().size());
    assert(!source->metadata().capabilities.materializes_full_matrix);
}

void test_bgen_adapter_preserves_metadata_shape() {
    const std::string prefix = first_existing_prefix({
        (source_root().parent_path() / "CosmicScanner-upload/examples/test_data").string(),
        (source_root().parent_path() / "CosmicScanner/tests/results/eb_format_consistency/bgen/ebfmt").string(),
        (source_root().parent_path() / "CosmicScanner/results/cfw_mouse_benchmark/scaled_harmonized/dryad_dosage/bgen").string()});
    if (prefix.empty()) return;
    cosmic::BgenReader reader;
    reader.open(prefix + ".bgen");
    auto source = cosmic::make_bgen_genotype_source(reader, prefix);
    assert(source->metadata().format == GenotypeStorageFormat::Bgen);
    assert(source->metadata().n_samples == reader.getNumSamples());
    assert(source->metadata().n_markers == reader.getNumVariants());
    assert(!source->metadata().capabilities.materializes_full_matrix);
}

void test_analysis_dataset_deterministic_construction() {
    std::vector<SampleKey> genotype{key("F1", "I1"), key("F2", "I2")};
    std::vector<SampleKey> phenotype{key("F2", "I2")};
    auto first = SampleRegistry::fromGenotypeOrder(genotype, phenotype);
    auto second = SampleRegistry::fromGenotypeOrder(genotype, phenotype);
    assert(first.size() == second.size());
    assert(first.samples()[0].key == second.samples()[0].key);
    assert(first.samples()[1].phenotype_row_index == second.samples()[1].phenotype_row_index);
    assert(first.diagnostics().phenotype_without_genotype == second.diagnostics().phenotype_without_genotype);
}

void test_old_new_representative_equivalence_metadata() {
    std::vector<std::string> fids{"0", "0", "0"};
    std::vector<std::string> iids{"sample1", "sample2", "sample3"};
    auto genotype_keys = cosmic::sample_keys_from_fid_iid(fids, iids);
    auto registry = SampleRegistry::fromGenotypeOrder(genotype_keys, genotype_keys);
    assert(registry.diagnostics().analysis_samples == fids.size());
    for (std::size_t i = 0; i < fids.size(); ++i) {
        assert(registry.samples()[i].key.fid == fids[i]);
        assert(registry.samples()[i].key.iid == iids[i]);
        assert(registry.samples()[i].genotype_index == i);
        assert(registry.samples()[i].phenotype_row_index == i);
    }
}

} // namespace

int main() {
    test_sample_registry_preserves_genotype_order();
    test_phenotype_rows_explicit_mapping();
    test_unmatched_ids_diagnostics();
    test_multi_trait_phenotype_dimensions();
    test_repeated_observations_can_coexist();
    test_covariate_alignment_mapping();
    test_phenotype_values_in_analysis_order();
    test_covariate_values_in_analysis_order();
    test_genotype_source_metadata_only();
    test_bed_adapter_preserves_metadata_shape();
    test_pgen_adapter_preserves_metadata_shape();
    test_bgen_adapter_preserves_metadata_shape();
    test_analysis_dataset_deterministic_construction();
    test_old_new_representative_equivalence_metadata();
    std::cout << "AnalysisDataset tests passed\n";
    return 0;
}
