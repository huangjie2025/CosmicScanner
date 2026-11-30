#include "models/repeatability_ss_output.h"

#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace cosmic {
namespace {

std::uint64_t hashAppend(std::uint64_t hash, const std::string& value) {
    constexpr std::uint64_t prime = 1099511628211ULL;
    for (unsigned char c : value) { hash ^= c; hash *= prime; }
    hash ^= 0xffU; hash *= prime;
    return hash;
}

std::string hexHash(std::uint64_t hash) {
    std::ostringstream out;
    out << std::hex << std::setw(16) << std::setfill('0') << hash;
    return out.str();
}

std::string jsonEscape(const std::string& value) {
    std::string out;
    for (char c : value) {
        if (c == '\\' || c == '"') out.push_back('\\');
        out.push_back(c);
    }
    return out;
}

void checkStream(const std::ofstream& stream, const std::string& path) {
    if (!stream) throw std::runtime_error("failed writing Repeatability ssGWAS output: " + path);
}

} // namespace

RepeatabilitySsOutputArtifacts writeRepeatabilitySsResults(
    const RepeatabilitySsOutputOptions& options,
    const RepeatabilitySsIndexMap& index,
    const RepeatabilitySsRelationships& relationships,
    const RepeatabilitySsFit& fit,
    const RepeatabilitySsMarkerResults& markers,
    const std::vector<RepeatabilitySsWindowResult>& windows) {
    if (options.prefix.empty()) throw std::invalid_argument("output prefix is empty");
    const int m = relationships.retained_marker_ids.size();
    if (markers.effect_per_a1.size() != m)
        throw std::invalid_argument("marker output dimensions do not match retained markers");
    const auto start = std::chrono::steady_clock::now();
    RepeatabilitySsOutputArtifacts result;
    result.effects_path = options.prefix + ".repeatability_ssgwas_effects.tsv";
    result.windows_path = options.prefix + ".repeatability_ssgwas_windows.tsv";
    result.metadata_path = options.prefix + ".repeatability_ssgwas_metadata.json";

    std::ofstream effects(result.effects_path);
    if (!effects) throw std::runtime_error("cannot open output: " + result.effects_path);
    effects << "SNP_ID\tCHR\tBP\tBIM_A1\tBIM_A2\tA1_FREQ\tALPHA_PER_A1\tALPHA_STD"
               "\tPREDICTOR_VARIANCE\tPREDICTOR_SD\tPREDICTION_ERROR_VARIANCE"
               "\tPREDICTION_ERROR_SD\tMARGINAL_VARIANCE_CONTRIBUTION\tSTATUS\n";
    effects << std::setprecision(17);
    for (int j = 0; j < m; ++j) {
        effects << relationships.retained_marker_ids[j] << '\t'
                << relationships.retained_chromosome[j] << '\t'
                << relationships.retained_position[j] << '\t'
                << relationships.retained_a1[j] << '\t'
                << relationships.retained_a2[j] << '\t'
                << relationships.frequency_a1(j) << '\t'
                << markers.effect_per_a1(j) << '\t'
                << markers.standardized_effect(j) << '\t'
                << markers.predictor_variance(j) << '\t'
                << markers.predictor_sd(j) << '\t'
                << markers.prediction_error_variance(j) << '\t'
                << markers.prediction_error_sd(j) << '\t'
                << markers.marker_variance_contribution(j) << '\t'
                << toString(fit.diagnostics.status) << '\n';
    }
    checkStream(effects, result.effects_path);

    std::ofstream window_file(result.windows_path);
    if (!window_file) throw std::runtime_error("cannot open output: " + result.windows_path);
    window_file << "CHR\tSTART\tEND\tN_MARKERS\tBACKSOLVED_MARKER_VARIANCE"
                   "\tMARKER_VARIANCE_PERCENT\tSTATUS\n" << std::setprecision(17);
    for (const auto& window : windows)
        window_file << window.chromosome << '\t' << window.start << '\t' << window.end << '\t'
                    << window.n_markers << '\t' << window.variance_contribution << '\t'
                    << window.variance_percent << '\t' << window.status << '\n';
    checkStream(window_file, result.windows_path);

    std::uint64_t genotype_hash = 1469598103934665603ULL;
    for (int j = 0; j < m; ++j) {
        genotype_hash = hashAppend(genotype_hash, relationships.retained_marker_ids[j]);
        genotype_hash = hashAppend(genotype_hash, relationships.retained_chromosome[j]);
        genotype_hash = hashAppend(genotype_hash, std::to_string(relationships.retained_position[j]));
        std::ostringstream values; values << std::setprecision(17)
            << relationships.frequency_a1(j) << ':' << relationships.centered_genotype.col(j).transpose();
        genotype_hash = hashAppend(genotype_hash, values.str());
    }
    std::uint64_t pedigree_hash = 1469598103934665603ULL;
    for (const auto& animal : index.pedigree()) {
        pedigree_hash = hashAppend(pedigree_hash, animal.id);
        pedigree_hash = hashAppend(pedigree_hash, animal.sire);
        pedigree_hash = hashAppend(pedigree_hash, animal.dam);
    }
    std::uint64_t record_hash = 1469598103934665603ULL;
    for (const auto& record : index.recordMap()) {
        record_hash = hashAppend(record_hash, std::to_string(record.source_index));
        record_hash = hashAppend(record_hash, std::to_string(record.pedigree_index));
    }

    std::ofstream metadata(result.metadata_path);
    if (!metadata) throw std::runtime_error("cannot open output: " + result.metadata_path);
    metadata << std::setprecision(17)
        << "{\n"
        << "  \"software_version\": \"" << jsonEscape(options.software_version) << "\",\n"
        << "  \"model\": \"RepeatabilitySingleStepModel_fixed_vc\",\n"
        << "  \"sigma_a2\": " << fit.parameters.sigma_a2 << ",\n"
        << "  \"sigma_pe2\": " << fit.parameters.sigma_pe2 << ",\n"
        << "  \"sigma_e2\": " << fit.parameters.sigma_e2 << ",\n"
        << "  \"tuning_a\": " << fit.parameters.tuning_a << ",\n"
        << "  \"tuning_b\": " << fit.parameters.tuning_b << ",\n"
        << "  \"blend_alpha\": " << fit.parameters.blend_alpha << ",\n"
        << "  \"S_RAW\": " << relationships.s_raw << ",\n"
        << "  \"retained_marker_count\": " << m << ",\n"
        << "  \"input_marker_count\": " << relationships.input_marker_count << ",\n"
        << "  \"filtered_all_missing\": " << relationships.all_missing_marker_count << ",\n"
        << "  \"filtered_monomorphic\": " << relationships.monomorphic_marker_count << ",\n"
        << "  \"filtered_zero_variance\": " << relationships.zero_variance_marker_count << ",\n"
        << "  \"genotype_marker_order_hash_fnv1a64\": \"" << hexHash(genotype_hash) << "\",\n"
        << "  \"pedigree_order_hash_fnv1a64\": \"" << hexHash(pedigree_hash) << "\",\n"
        << "  \"phenotype_record_map_hash_fnv1a64\": \"" << hexHash(record_hash) << "\",\n"
        << "  \"uncertainty_method\": \"" << jsonEscape(options.uncertainty_method) << "\",\n"
        << "  \"uncertainty_interpretation\": \"predictor_and_prediction_error_not_fixed_marker_SE\",\n"
        << "  \"association_p_value_emitted\": false,\n"
        << "  \"solver\": \"dense_LDLT_selected_columns\",\n"
        << "  \"n_animals\": " << fit.diagnostics.n_animals << ",\n"
        << "  \"n_genotyped\": " << fit.diagnostics.n_genotyped << ",\n"
        << "  \"n_records\": " << fit.diagnostics.n_records << ",\n"
        << "  \"mme_dimension\": " << fit.diagnostics.mme_dimension << ",\n"
        << "  \"selected_solve_seconds\": " << fit.diagnostics.selected_solve_seconds << ",\n"
        << "  \"selected_solve_backward_error\": " << fit.diagnostics.selected_solve_backward_error << ",\n"
        << "  \"selected_block_memory_mib\": " << fit.diagnostics.selected_block_memory_mib << ",\n"
        << "  \"marker_block_size\": " << markers.marker_block_size << ",\n"
        << "  \"backsolve_seconds\": " << markers.backsolve_seconds << ",\n"
        << "  \"uncertainty_seconds\": " << markers.uncertainty_seconds << ",\n"
        << "  \"backsolve_identity_relative_error\": " << markers.reconstruction_relative_error << ",\n"
        << "  \"covariance_decomposition_relative_error\": " << markers.covariance_decomposition_relative_error << ",\n"
        << "  \"numeric_status\": \"" << toString(fit.diagnostics.status) << "\",\n"
        << "  \"benchmark_grade\": \"" << toString(fit.diagnostics.benchmark_grade) << "\",\n"
        << "  \"window_marker_count\": " << options.window.marker_count << ",\n"
        << "  \"window_step\": " << options.window.step << ",\n"
        << "  \"marker_variance_definition\": \"2p(1-p)*alpha_per_A1^2; not total genetic variance\"\n"
        << "}\n";
    checkStream(metadata, result.metadata_path);
    result.output_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    return result;
}

} // namespace cosmic
