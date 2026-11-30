#include "run_manifest.h"

#include <cassert>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>

using namespace cosmic;

namespace {

std::string read_all(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

void test_json_escaping() {
    JsonValue j = JsonValue::object();
    j.set("quote", JsonValue::string("a\"b"));
    j.set("backslash", JsonValue::string("a\\b"));
    j.set("newline", JsonValue::string("a\nb"));
    j.set("unicode", JsonValue::string("trait_utf8"));
    const auto s = j.dump();
    assert(s.find("\"a\\\"b\"") != std::string::npos);
    assert(s.find("\"a\\\\b\"") != std::string::npos);
    assert(s.find("\"a\\nb\"") != std::string::npos);
}

void test_nonfinite_json_numbers_are_null() {
    JsonValue j = JsonValue::object();
    j.set("nan", JsonValue::number(std::numeric_limits<double>::quiet_NaN()));
    j.set("inf", JsonValue::number(std::numeric_limits<double>::infinity()));
    const auto s = j.dump();
    assert(s.find("\"nan\": null") != std::string::npos);
    assert(s.find("\"inf\": null") != std::string::npos);
}

void test_validation_serialization() {
    ValidationReport report;
    report.pass(ValidationStage::PreRun, "OK", "unit", "pass");
    report.warning(ValidationStage::Runtime, "WARN", "unit", "warn");
    auto json = validation_report_manifest(report);
    const auto s = json.dump();
    assert(s.find("\"status\": \"WARNING\"") != std::string::npos);
    assert(s.find("\"passes\": 1") != std::string::npos);
    assert(s.find("\"warnings\": 1") != std::string::npos);
    assert(s.find("\"OK\"") == std::string::npos);
    assert(s.find("\"WARN\"") != std::string::npos);
}

void test_solver_plan_unknown_budget() {
    SolverRequest req;
    req.model_type = "unit";
    req.n_samples = 10;
    req.n_markers = 20;
    req.system_dimension = 10;
    req.requested_solver_label = "auto";
    req.current_solver_label = "dense";
    const auto plan = plan_solver(req);
    const auto s = solver_plan_manifest(plan).dump();
    assert(s.find("\"memory_budget_bytes\": null") != std::string::npos);
    assert(s.find("\"memory_budget_source\": \"UNKNOWN\"") != std::string::npos);
    assert(s.find("\"diagnostic_only\": true") != std::string::npos);
    assert(s.find("\"current_actual\"") != std::string::npos);
    assert(s.find("\"recommended\"") != std::string::npos);
}

void test_analysis_dataset_serialization() {
    std::vector<SampleKey> keys = {make_iid_sample_key("id1"), make_iid_sample_key("id2")};
    AnalysisDataset dataset;
    dataset.setSampleRegistry(SampleRegistry::fromGenotypeOrder(keys, keys));
    dataset.setPhenotypeTable(phenotype_table_from_records(keys, {1.0, 2.0}, {"trait_a"}));
    GenotypeSourceMetadata meta;
    meta.format = GenotypeStorageFormat::PlinkBed;
    meta.n_samples = 2;
    meta.n_markers = 3;
    meta.sample_order = keys;
    meta.capabilities.supports_streaming = true;
    meta.capabilities.materializes_full_matrix = false;
    dataset.setGenotypeSource(std::make_shared<MetadataOnlyGenotypeSource>(std::move(meta)));
    const auto s = analysis_dataset_manifest(dataset).dump();
    assert(s.find("\"n_samples_analysis\": 2") != std::string::npos);
    assert(s.find("\"n_markers\": 3") != std::string::npos);
    assert(s.find("\"trait_a\"") != std::string::npos);
    assert(s.find("\"materializes_full_matrix\": false") != std::string::npos);
}

void test_atomic_write() {
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "panomics_manifest_unit";
    std::filesystem::create_directories(dir);
    const auto path = (dir / "manifest.json").string();
    JsonValue j = JsonValue::object();
    j.set("schema_version", JsonValue::string("1"));
    write_json_atomic(path, j);
    const auto s = read_all(path);
    assert(s.find("\"schema_version\": \"1\"") != std::string::npos);
    for (const auto& entry : std::filesystem::directory_iterator(dir)) {
        assert(entry.path().filename().string().find(".tmp.") == std::string::npos);
    }
    std::filesystem::remove_all(dir);
}

} // namespace

int main() {
    test_json_escaping();
    test_nonfinite_json_numbers_are_null();
    test_validation_serialization();
    test_solver_plan_unknown_budget();
    test_analysis_dataset_serialization();
    test_atomic_write();
    return 0;
}
