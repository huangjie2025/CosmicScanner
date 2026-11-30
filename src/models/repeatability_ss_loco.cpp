#include "models/repeatability_ss_loco.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <set>
#include <stdexcept>

namespace cosmic {
namespace {
using Clock = std::chrono::steady_clock;

RepeatabilitySsGenotype subset(const RepeatabilitySsGenotype& source,
                               const std::vector<int>& columns) {
    RepeatabilitySsGenotype out;
    out.dosage_a1.resize(source.dosage_a1.rows(), columns.size());
    for (int k = 0; k < static_cast<int>(columns.size()); ++k) {
        const int j = columns[k];
        out.dosage_a1.col(k) = source.dosage_a1.col(j);
        out.marker_ids.push_back(source.marker_ids.at(j));
        if (!source.chromosome.empty()) out.chromosome.push_back(source.chromosome.at(j));
        if (!source.position.empty()) out.position.push_back(source.position.at(j));
        if (!source.a1.empty()) out.a1.push_back(source.a1.at(j));
        if (!source.a2.empty()) out.a2.push_back(source.a2.at(j));
    }
    return out;
}
}

std::vector<std::string> repeatabilitySsChromosomes(
    const RepeatabilitySsGenotype& genotype) {
    if (genotype.chromosome.size() != genotype.marker_ids.size())
        throw std::invalid_argument("LOCO requires one chromosome label per marker");
    std::set<std::string> unique;
    for (const auto& chromosome : genotype.chromosome) {
        if (chromosome.empty() || chromosome == "NA")
            throw std::invalid_argument("LOCO marker has missing chromosome label");
        unique.insert(chromosome);
    }
    return {unique.begin(), unique.end()};
}

RepeatabilitySsLocoPartition buildRepeatabilitySsLocoPartition(
    const RepeatabilitySsIndexMap& index, const RepeatabilitySsGenotype& genotype,
    const RepeatabilitySsFixedVc& parameters, const std::string& excluded_chromosome) {
    const auto begin = Clock::now();
    RepeatabilitySsLocoPartition out;
    out.excluded_chromosome = excluded_chromosome;
    out.parameters = parameters;
    (void)repeatabilitySsChromosomes(genotype);
    for (int j = 0; j < static_cast<int>(genotype.marker_ids.size()); ++j) {
        if (genotype.chromosome[j] == excluded_chromosome)
            out.excluded_input_markers.push_back(j);
        else
            out.included_input_markers.push_back(j);
    }
    if (out.excluded_input_markers.empty())
        throw std::invalid_argument("LOCO excluded chromosome is absent: " + excluded_chromosome);
    if (out.included_input_markers.empty())
        throw std::invalid_argument("LOCO cannot exclude all markers");
    out.relationships = buildRepeatabilitySsRelationships(
        index, subset(genotype, out.included_input_markers), parameters);
    for (const auto& chromosome : out.relationships.retained_chromosome)
        if (chromosome == excluded_chromosome)
            throw std::runtime_error("LOCO excluded marker leaked into relationship matrix");
    out.construction_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    return out;
}

RepeatabilitySsLocoBacksolveResult backsolveRepeatabilitySsLocoTarget(
    const RepeatabilitySsIndexMap& index, const RepeatabilitySsGenotype& genotype,
    const RepeatabilitySsLocoPartition& partition,
    const Eigen::VectorXd& additive_effects_full_pedigree,
    const Eigen::MatrixXd& additive_pev_genotyped) {
    if (additive_effects_full_pedigree.size() != index.nAnimals() ||
        additive_pev_genotyped.rows() != index.nGenotyped() ||
        additive_pev_genotyped.cols() != index.nGenotyped())
        throw std::invalid_argument("LOCO target backsolve dimension mismatch");
    RepeatabilitySsLocoBacksolveResult out;
    std::vector<Eigen::VectorXd> centered;
    for (int j : partition.excluded_input_markers) {
        double sum = 0.0; int observed = 0;
        for (int i = 0; i < genotype.dosage_a1.rows(); ++i) {
            const double value = genotype.dosage_a1(i, j);
            if (std::isnan(value)) continue;
            if (!std::isfinite(value) || value < 0.0 || value > 2.0)
                throw std::invalid_argument("invalid target BIM_A1 dosage");
            sum += value; ++observed;
        }
        if (observed == 0) continue;
        const double mean = sum / observed, p = mean / 2.0;
        if (!(p > 0.0 && p < 1.0)) continue;
        Eigen::VectorXd column(genotype.dosage_a1.rows());
        for (int i = 0; i < column.size(); ++i) {
            double value = genotype.dosage_a1(i, j);
            if (std::isnan(value)) value = mean;
            column(i) = value - mean;
        }
        if (!(column.squaredNorm() > 0.0)) continue;
        out.input_marker_indices.push_back(j); centered.push_back(column);
        out.target_s_raw += 2.0 * p * (1.0 - p);
    }
    if (centered.empty() || !(out.target_s_raw > 0.0))
        throw std::runtime_error("LOCO target chromosome has no usable markers");
    out.centered_genotype.resize(index.nGenotyped(), centered.size());
    out.frequency_a1.resize(centered.size());
    for (int k = 0; k < static_cast<int>(centered.size()); ++k) {
        out.centered_genotype.col(k) = centered[k];
        const int j = out.input_marker_indices[k];
        double sum = 0.0; int observed = 0;
        for (int i = 0; i < genotype.dosage_a1.rows(); ++i)
            if (!std::isnan(genotype.dosage_a1(i, j))) { sum += genotype.dosage_a1(i, j); ++observed; }
        out.frequency_a1(k) = sum / (2.0 * observed);
    }
    Eigen::LLT<Eigen::MatrixXd> factor(partition.relationships.g_effect);
    if (factor.info() != Eigen::Success) throw std::runtime_error("LOCO G_EFFECT factorization failed");
    Eigen::VectorXd ag(index.nGenotyped());
    for (int g = 0; g < index.nGenotyped(); ++g)
        ag(g) = additive_effects_full_pedigree(index.pedigreeIndexForGenotype(g));
    const Eigen::MatrixXd b = factor.solve(out.centered_genotype).transpose() /
        out.target_s_raw;
    out.effect_per_a1 = b * ag;
    out.prediction_error_variance = (b * additive_pev_genotyped * b.transpose()).diagonal();
    const Eigen::MatrixXd predictor_cov =
        partition.parameters.sigma_a2 * partition.relationships.g_effect - additive_pev_genotyped;
    out.predictor_variance = (b * predictor_cov * b.transpose()).diagonal();
    out.reconstruction_relative_error =
        (out.centered_genotype * out.effect_per_a1 - ag).norm() / std::max(1.0, ag.norm());
    return out;
}

} // namespace cosmic
