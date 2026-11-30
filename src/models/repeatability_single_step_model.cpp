#include "models/repeatability_single_step_model.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <unordered_set>

namespace cosmic {
namespace {

using Clock = std::chrono::steady_clock;

bool finiteMatrix(const Eigen::MatrixXd& x) { return x.allFinite(); }

double secondsSince(const Clock::time_point& start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

double symmetryError(const Eigen::MatrixXd& x) {
    const double scale = std::max(1.0, x.norm());
    return (x - x.transpose()).norm() / scale;
}

double conditionEstimateSymmetric(const Eigen::MatrixXd& x, bool require_positive) {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(0.5 * (x + x.transpose()));
    if (eig.info() != Eigen::Success) return std::numeric_limits<double>::infinity();
    const auto values = eig.eigenvalues();
    const double largest = values.cwiseAbs().maxCoeff();
    const double smallest = require_positive ? values.minCoeff() : values.cwiseAbs().minCoeff();
    if (!(smallest > 0.0) || !std::isfinite(largest)) {
        return std::numeric_limits<double>::infinity();
    }
    return largest / smallest;
}

Eigen::MatrixXd strictSpdInverse(const Eigen::MatrixXd& matrix,
                                 const std::string& label) {
    if (matrix.rows() == 0 || matrix.rows() != matrix.cols() || !finiteMatrix(matrix)) {
        throw std::runtime_error(label + " must be a finite non-empty square matrix");
    }
    const Eigen::MatrixXd sym = 0.5 * (matrix + matrix.transpose());
    Eigen::LLT<Eigen::MatrixXd> llt(sym);
    if (llt.info() != Eigen::Success) {
        throw std::runtime_error(label + " is not strictly positive definite (no ridge applied)");
    }
    Eigen::MatrixXd inverse = llt.solve(Eigen::MatrixXd::Identity(sym.rows(), sym.cols()));
    if (llt.info() != Eigen::Success || !finiteMatrix(inverse)) {
        throw std::runtime_error("failed to solve inverse for " + label);
    }
    return 0.5 * (inverse + inverse.transpose());
}

void validateParameters(const RepeatabilitySsFixedVc& p) {
    if (!(std::isfinite(p.sigma_a2) && p.sigma_a2 > 0.0))
        throw std::invalid_argument("sigma_a2 must be finite and > 0");
    if (!(std::isfinite(p.sigma_pe2) && p.sigma_pe2 >= 0.0))
        throw std::invalid_argument("sigma_pe2 must be finite and >= 0");
    if (!(std::isfinite(p.sigma_e2) && p.sigma_e2 > 0.0))
        throw std::invalid_argument("sigma_e2 must be finite and > 0");
    if (!(std::isfinite(p.tuning_b) && p.tuning_b > 0.0))
        throw std::invalid_argument("tuning_b must be finite and > 0");
    if (!(std::isfinite(p.tuning_a) && p.tuning_a >= 0.0))
        throw std::invalid_argument("tuning_a must be finite and >= 0");
    if (!(std::isfinite(p.blend_alpha) && p.blend_alpha >= 0.0 && p.blend_alpha <= 1.0))
        throw std::invalid_argument("blend_alpha must be finite and in [0,1]");
}

} // namespace

void RepeatabilitySsIndexMap::build(
    const std::vector<PedigreeRecord>& pedigree,
    const std::vector<RepeatabilitySsSample>& genotype_samples,
    const std::vector<RepeatabilitySsRecord>& records) {
    if (pedigree.empty()) throw std::invalid_argument("pedigree is empty");
    if (records.empty()) throw std::invalid_argument("phenotype record set is empty");
    // Reuse the shared loader for duplicate IDs, unknown parents and cycle checks.
    PedigreeRelationship checked;
    checked.load(pedigree);
    (void)checked.buildAInverse();

    pedigree_ = pedigree;
    pedigree_by_id_.clear();
    for (int i = 0; i < static_cast<int>(pedigree_.size()); ++i)
        pedigree_by_id_.emplace(pedigree_[i].id, i);

    genotype_to_pedigree_.clear();
    pedigree_to_genotype_.assign(pedigree_.size(), -1);
    std::unordered_set<std::string> sample_keys;
    for (int i = 0; i < static_cast<int>(genotype_samples.size()); ++i) {
        const auto& sample = genotype_samples[i];
        const std::string key = sample.fid + "\t" + sample.iid;
        if (!sample_keys.insert(key).second)
            throw std::invalid_argument("duplicate genotype FID/IID: " + sample.fid + "/" + sample.iid);
        const int ped = resolve(sample.fid, sample.iid, "genotype sample");
        if (pedigree_to_genotype_[ped] >= 0)
            throw std::invalid_argument("multiple genotype samples resolve to pedigree ID " + pedigree_[ped].id);
        pedigree_to_genotype_[ped] = i;
        genotype_to_pedigree_.push_back(ped);
    }

    records_.clear();
    records_.reserve(records.size());
    std::unordered_set<std::size_t> source_indices;
    for (int i = 0; i < static_cast<int>(records.size()); ++i) {
        if (!source_indices.insert(records[i].source_index).second)
            throw std::invalid_argument("duplicate phenotype source_index " +
                                        std::to_string(records[i].source_index));
        const int ped = resolve(records[i].fid, records[i].iid, "phenotype record");
        records_.push_back({static_cast<std::size_t>(i), records[i].source_index, ped, ped});
    }
}

int RepeatabilitySsIndexMap::resolve(const std::string& fid, const std::string& iid,
                                     const std::string& context) const {
    if (fid.empty() || iid.empty())
        throw std::invalid_argument(context + " has empty FID or IID");
    std::set<int> candidates;
    for (const std::string& key : {iid, fid + ":" + iid}) {
        auto it = pedigree_by_id_.find(key);
        if (it != pedigree_by_id_.end()) candidates.insert(it->second);
    }
    if (fid == iid) {
        auto it = pedigree_by_id_.find(fid);
        if (it != pedigree_by_id_.end()) candidates.insert(it->second);
    }
    if (candidates.empty())
        throw std::invalid_argument("unknown " + context + " FID/IID: " + fid + "/" + iid);
    if (candidates.size() != 1)
        throw std::invalid_argument("ambiguous " + context + " FID/IID: " + fid + "/" + iid);
    return *candidates.begin();
}

int RepeatabilitySsIndexMap::pedigreeIndex(const std::string& id) const {
    auto it = pedigree_by_id_.find(id);
    if (it == pedigree_by_id_.end()) throw std::out_of_range("unknown pedigree ID: " + id);
    return it->second;
}

int RepeatabilitySsIndexMap::genotypeIndexForPedigree(int pedigree_index) const {
    if (pedigree_index < 0 || pedigree_index >= static_cast<int>(pedigree_to_genotype_.size()))
        throw std::out_of_range("pedigree index out of range");
    return pedigree_to_genotype_[pedigree_index];
}

int RepeatabilitySsIndexMap::pedigreeIndexForGenotype(int genotype_index) const {
    if (genotype_index < 0 || genotype_index >= static_cast<int>(genotype_to_pedigree_.size()))
        throw std::out_of_range("genotype index out of range");
    return genotype_to_pedigree_[genotype_index];
}

RepeatabilitySsDesign buildRepeatabilitySsDesign(
    const RepeatabilitySsIndexMap& index,
    const std::vector<RepeatabilitySsRecord>& records,
    const std::vector<std::string>& quantitative_names,
    const std::vector<std::string>& categorical_names,
    bool materialize_incidence) {
    if (static_cast<int>(records.size()) != index.nRecords())
        throw std::invalid_argument("record count does not match index map");
    std::vector<std::vector<std::string>> levels(categorical_names.size());
    for (const auto& r : records) {
        if (r.quantitative.size() != quantitative_names.size() ||
            r.categorical.size() != categorical_names.size())
            throw std::invalid_argument("record covariate count does not match covariate specification");
        if (!std::isfinite(r.phenotype)) throw std::invalid_argument("non-finite phenotype");
        if (!(std::isfinite(r.weight) && r.weight > 0.0))
            throw std::invalid_argument("record weight must be finite and > 0");
        for (double value : r.quantitative)
            if (!std::isfinite(value)) throw std::invalid_argument("missing/non-finite quantitative covariate");
        for (std::size_t j = 0; j < r.categorical.size(); ++j) {
            if (r.categorical[j].empty() || r.categorical[j] == "NA" || r.categorical[j] == ".")
                throw std::invalid_argument("missing categorical covariate");
            levels[j].push_back(r.categorical[j]);
        }
    }
    int columns = 1 + static_cast<int>(quantitative_names.size());
    for (auto& values : levels) {
        std::sort(values.begin(), values.end());
        values.erase(std::unique(values.begin(), values.end()), values.end());
        if (values.empty()) throw std::invalid_argument("categorical covariate has no levels");
        columns += static_cast<int>(values.size()) - 1;
    }

    RepeatabilitySsDesign out;
    const int n = index.nRecords();
    out.y.resize(n);
    out.weights.resize(n);
    out.x = Eigen::MatrixXd::Zero(n, columns);
    if (materialize_incidence) {
        out.za = Eigen::MatrixXd::Zero(n, index.nAnimals());
        out.zpe = Eigen::MatrixXd::Zero(n, index.nPeEffects());
    }
    out.column_names.push_back("intercept");
    for (const auto& name : quantitative_names) out.column_names.push_back(name);
    int col = 1 + static_cast<int>(quantitative_names.size());
    for (std::size_t j = 0; j < levels.size(); ++j) {
        out.categorical_baselines.push_back(levels[j][0]);
        for (std::size_t k = 1; k < levels[j].size(); ++k)
            out.column_names.push_back(categorical_names[j] + "=" + levels[j][k]);
    }
    for (int i = 0; i < n; ++i) {
        const auto& r = records[i];
        out.y(i) = r.phenotype;
        out.weights(i) = r.weight;
        out.x(i, 0) = 1.0;
        for (int j = 0; j < static_cast<int>(r.quantitative.size()); ++j) out.x(i, 1 + j) = r.quantitative[j];
        col = 1 + static_cast<int>(quantitative_names.size());
        for (std::size_t j = 0; j < levels.size(); ++j) {
            for (std::size_t k = 1; k < levels[j].size(); ++k)
                out.x(i, col++) = r.categorical[j] == levels[j][k] ? 1.0 : 0.0;
        }
        if (materialize_incidence) {
            const auto& record = index.recordMap()[i];
            out.za(i, record.pedigree_index) = 1.0;
            out.zpe(i, record.pe_index) = 1.0;
        }
    }
    Eigen::FullPivLU<Eigen::MatrixXd> rank_check(out.x);
    out.rank = rank_check.rank();
    if (out.rank != out.x.cols())
        throw std::invalid_argument("fixed-effect design matrix is rank deficient");
    return out;
}

RepeatabilitySsRelationships buildRepeatabilitySsRelationships(
    const RepeatabilitySsIndexMap& index,
    const RepeatabilitySsGenotype& genotype,
    const RepeatabilitySsFixedVc& parameters) {
    validateParameters(parameters);
    const auto begin = Clock::now();
    if (genotype.dosage_a1.rows() != index.nGenotyped() ||
        genotype.dosage_a1.cols() != static_cast<int>(genotype.marker_ids.size()))
        throw std::invalid_argument("genotype matrix dimensions do not match samples/markers");
    const auto annotation_size_ok = [&](std::size_t size) {
        return size == 0 || size == genotype.marker_ids.size();
    };
    if (!annotation_size_ok(genotype.chromosome.size()) ||
        !annotation_size_ok(genotype.position.size()) ||
        !annotation_size_ok(genotype.a1.size()) || !annotation_size_ok(genotype.a2.size()))
        throw std::invalid_argument("marker annotation dimensions do not match marker IDs");
    if (index.nGenotyped() == 0) throw std::invalid_argument("no genotyped animals");
    std::unordered_set<std::string> marker_ids;
    for (const auto& id : genotype.marker_ids)
        if (id.empty() || !marker_ids.insert(id).second)
            throw std::invalid_argument("empty or duplicate marker ID: " + id);

    RepeatabilitySsRelationships out;
    out.input_marker_count = genotype.dosage_a1.cols();
    PedigreeRelationship pedigree;
    pedigree.load(index.pedigree());
    out.a_inverse = Eigen::MatrixXd(pedigree.buildAInverse());
    out.a = strictSpdInverse(out.a_inverse, "A_inverse");
    const auto& typed = index.genotypeToPedigree();
    out.a22.resize(typed.size(), typed.size());
    for (int i = 0; i < out.a22.rows(); ++i)
        for (int j = 0; j < out.a22.cols(); ++j) out.a22(i, j) = out.a(typed[i], typed[j]);
    out.a22_inverse = strictSpdInverse(out.a22, "A22");

    std::vector<Eigen::VectorXd> retained;
    std::vector<double> frequencies;
    for (int j = 0; j < genotype.dosage_a1.cols(); ++j) {
        double sum = 0.0;
        int observed = 0;
        for (int i = 0; i < genotype.dosage_a1.rows(); ++i) {
            const double value = genotype.dosage_a1(i, j);
            if (std::isnan(value)) continue;
            if (!std::isfinite(value) || value < 0.0 || value > 2.0)
                throw std::invalid_argument("invalid BIM_A1 dosage at marker " + genotype.marker_ids[j]);
            sum += value;
            ++observed;
        }
        if (observed == 0) { ++out.all_missing_marker_count; continue; }
        const double mean = sum / observed;
        const double p = mean / 2.0;
        if (!(p > 0.0 && p < 1.0)) { ++out.monomorphic_marker_count; continue; }
        Eigen::VectorXd centered(genotype.dosage_a1.rows());
        for (int i = 0; i < centered.size(); ++i) {
            double value = genotype.dosage_a1(i, j);
            if (std::isnan(value)) value = mean;
            centered(i) = value - mean;
        }
        if (!(centered.squaredNorm() > 0.0)) { ++out.zero_variance_marker_count; continue; }
        retained.push_back(centered);
        frequencies.push_back(p);
        out.retained_marker_indices.push_back(j);
        out.retained_marker_ids.push_back(genotype.marker_ids[j]);
        out.retained_chromosome.push_back(genotype.chromosome.empty() ? "NA" : genotype.chromosome[j]);
        out.retained_position.push_back(genotype.position.empty() ? j + 1 : genotype.position[j]);
        out.retained_a1.push_back(genotype.a1.empty() ? "A1" : genotype.a1[j]);
        out.retained_a2.push_back(genotype.a2.empty() ? "A2" : genotype.a2[j]);
        out.s_raw += 2.0 * p * (1.0 - p);
    }
    if (retained.empty() || !(std::isfinite(out.s_raw) && out.s_raw > 0.0))
        throw std::invalid_argument("no valid markers or S_RAW <= 0");
    out.centered_genotype.resize(index.nGenotyped(), retained.size());
    out.frequency_a1.resize(retained.size());
    for (int j = 0; j < static_cast<int>(retained.size()); ++j) {
        out.centered_genotype.col(j) = retained[j];
        out.frequency_a1(j) = frequencies[j];
    }
    out.g_raw = out.centered_genotype * out.centered_genotype.transpose() / out.s_raw;
    out.g_raw = 0.5 * (out.g_raw + out.g_raw.transpose());
    out.g_tuned = parameters.tuning_b * out.g_raw +
        parameters.tuning_a * Eigen::MatrixXd::Ones(out.g_raw.rows(), out.g_raw.cols());
    const double psd_tol = 1e-12 * std::max(1.0, out.g_tuned.norm());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> tuned_eig(out.g_tuned);
    if (tuned_eig.info() != Eigen::Success || tuned_eig.eigenvalues().minCoeff() < -psd_tol)
        throw std::runtime_error("G_TUNED failed PSD check");
    out.g_effect = (1.0 - parameters.blend_alpha) * out.g_tuned +
        parameters.blend_alpha * Eigen::MatrixXd::Identity(out.g_tuned.rows(), out.g_tuned.cols());
    const Eigen::MatrixXd g_inverse = strictSpdInverse(out.g_effect, "G_EFFECT");
    out.g_effect_condition_estimate = conditionEstimateSymmetric(out.g_effect, true);

    out.h_inverse = out.a_inverse;
    const Eigen::MatrixXd correction = g_inverse - out.a22_inverse;
    for (int i = 0; i < static_cast<int>(typed.size()); ++i)
        for (int j = 0; j < static_cast<int>(typed.size()); ++j)
            out.h_inverse(typed[i], typed[j]) += correction(i, j);
    out.h_inverse = 0.5 * (out.h_inverse + out.h_inverse.transpose());
    out.h = strictSpdInverse(out.h_inverse, "H_inverse");
    Eigen::MatrixXd hgg(typed.size(), typed.size());
    for (int i = 0; i < hgg.rows(); ++i)
        for (int j = 0; j < hgg.cols(); ++j) hgg(i, j) = out.h(typed[i], typed[j]);
    const double parity = (hgg - out.g_effect).norm() / std::max(1.0, out.g_effect.norm());
    if (parity > 2e-10) throw std::runtime_error("H_gg != G_EFFECT under tau=omega=1");
    out.construction_seconds = secondsSince(begin);
    return out;
}

RepeatabilitySingleStepModel::RepeatabilitySingleStepModel(
    RepeatabilitySsIndexMap index, RepeatabilitySsDesign design,
    RepeatabilitySsRelationships relationships, RepeatabilitySsFixedVc parameters)
    : index_(std::move(index)), design_(std::move(design)),
      relationships_(std::move(relationships)), parameters_(parameters) {
    validateParameters(parameters_);
}

RepeatabilitySsFit RepeatabilitySingleStepModel::fit() const {
    RepeatabilitySsFit out;
    out.parameters = parameters_;
    out.diagnostics.relationship_seconds = relationships_.construction_seconds;
    const int p = design_.x.cols();
    const int na = index_.nAnimals();
    const bool has_pe = parameters_.sigma_pe2 > 0.0;
    const int npe = has_pe ? index_.nPeEffects() : 0;
    const int dimension = p + na + npe;
    out.diagnostics.n_animals = na;
    out.diagnostics.n_genotyped = index_.nGenotyped();
    out.diagnostics.n_records = index_.nRecords();
    out.diagnostics.n_markers = static_cast<int>(relationships_.retained_marker_ids.size());
    out.diagnostics.mme_dimension = dimension;
    out.diagnostics.g_effect_condition_estimate = relationships_.g_effect_condition_estimate;
    const auto assembly_start = Clock::now();
    const Eigen::MatrixXd w = design_.weights.asDiagonal();
    const Eigen::MatrixXd xtw = design_.x.transpose() * w;
    const Eigen::MatrixXd zatw = design_.za.transpose() * w;
    out.lhs = Eigen::MatrixXd::Zero(dimension, dimension);
    out.rhs = Eigen::VectorXd::Zero(dimension);
    out.lhs.block(0, 0, p, p) = xtw * design_.x;
    out.lhs.block(0, p, p, na) = xtw * design_.za;
    out.lhs.block(p, 0, na, p) = out.lhs.block(0, p, p, na).transpose();
    out.lhs.block(p, p, na, na) = zatw * design_.za +
        (parameters_.sigma_e2 / parameters_.sigma_a2) * relationships_.h_inverse;
    out.rhs.segment(0, p) = xtw * design_.y;
    out.rhs.segment(p, na) = zatw * design_.y;
    if (has_pe) {
        const Eigen::MatrixXd zptw = design_.zpe.transpose() * w;
        out.lhs.block(0, p + na, p, npe) = xtw * design_.zpe;
        out.lhs.block(p + na, 0, npe, p) = out.lhs.block(0, p + na, p, npe).transpose();
        out.lhs.block(p, p + na, na, npe) = zatw * design_.zpe;
        out.lhs.block(p + na, p, npe, na) = out.lhs.block(p, p + na, na, npe).transpose();
        out.lhs.block(p + na, p + na, npe, npe) = zptw * design_.zpe +
            (parameters_.sigma_e2 / parameters_.sigma_pe2) * Eigen::MatrixXd::Identity(npe, npe);
        out.rhs.segment(p + na, npe) = zptw * design_.y;
    }
    out.lhs = 0.5 * (out.lhs + out.lhs.transpose());
    out.diagnostics.assembly_seconds = secondsSince(assembly_start);
    out.diagnostics.symmetry_error = symmetryError(out.lhs);
    out.diagnostics.matrix_memory_mib =
        static_cast<double>(out.lhs.size() * sizeof(double)) / (1024.0 * 1024.0);

    std::vector<int> counts(na, 0);
    for (const auto& record : index_.recordMap()) ++counts[record.pedigree_index];
    out.diagnostics.pe_residual_variance_identifiable =
        !has_pe || *std::max_element(counts.begin(), counts.end()) > 1;

    const auto solve_start = Clock::now();
    Eigen::LDLT<Eigen::MatrixXd> solver(out.lhs);
    if (solver.info() != Eigen::Success || !solver.isPositive()) {
        out.diagnostics.status = RepeatabilitySsNumericStatus::FAILED;
        out.diagnostics.message = "MME LDLT factorization failed";
        return out;
    }
    const Eigen::VectorXd solution = solver.solve(out.rhs);
    out.diagnostics.solve_seconds = secondsSince(solve_start);
    if (solver.info() != Eigen::Success || !solution.allFinite()) {
        out.diagnostics.status = RepeatabilitySsNumericStatus::FAILED;
        out.diagnostics.message = "MME solve returned non-finite values";
        return out;
    }
    out.fixed_effects = solution.segment(0, p);
    out.additive_effects = solution.segment(p, na);
    out.pe_effects = has_pe ? solution.segment(p + na, npe) : Eigen::VectorXd();

    // Selected inverse: solve C X = E only for genotyped additive positions.
    const auto selected_start = Clock::now();
    const int ng = index_.nGenotyped();
    const int batch_size = std::min(64, std::max(1, ng));
    out.diagnostics.selected_rhs_batch_size = batch_size;
    out.additive_pev_genotyped = Eigen::MatrixXd::Zero(ng, ng);
    double selected_backward_error = 0.0;
    for (int first = 0; first < ng; first += batch_size) {
        const int width = std::min(batch_size, ng - first);
        Eigen::MatrixXd e = Eigen::MatrixXd::Zero(dimension, width);
        for (int j = 0; j < width; ++j) {
            const int pedigree_index = index_.pedigreeIndexForGenotype(first + j);
            e(p + pedigree_index, j) = 1.0;
        }
        const Eigen::MatrixXd columns = solver.solve(e);
        if (solver.info() != Eigen::Success || !columns.allFinite())
            throw std::runtime_error("selected additive PEV solve failed");
        for (int i = 0; i < ng; ++i) {
            const int pedigree_index = index_.pedigreeIndexForGenotype(i);
            out.additive_pev_genotyped.block(i, first, 1, width) =
                parameters_.sigma_e2 * columns.block(p + pedigree_index, 0, 1, width);
        }
        const Eigen::MatrixXd selected_residual = out.lhs * columns - e;
        const double denominator_selected = out.lhs.norm() * columns.norm() + e.norm();
        selected_backward_error = std::max(selected_backward_error,
            selected_residual.norm() / std::max(denominator_selected,
                                                std::numeric_limits<double>::min()));
    }
    out.additive_pev_genotyped = 0.5 *
        (out.additive_pev_genotyped + out.additive_pev_genotyped.transpose());
    out.diagnostics.selected_solve_seconds = secondsSince(selected_start);
    out.diagnostics.selected_solve_backward_error = selected_backward_error;
    out.diagnostics.selected_block_memory_mib =
        static_cast<double>(out.additive_pev_genotyped.size() * sizeof(double)) /
        (1024.0 * 1024.0);
    const double covariance_tolerance = 1e-10 * std::max(1.0, out.additive_pev_genotyped.norm());
    if ((out.additive_pev_genotyped.diagonal().array() < -covariance_tolerance).any())
        throw std::runtime_error("additive PEV has a materially negative diagonal");
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> pev_eigen(out.additive_pev_genotyped);
    if (pev_eigen.info() != Eigen::Success || pev_eigen.eigenvalues().minCoeff() < -covariance_tolerance)
        throw std::runtime_error("additive PEV failed PSD validation");
    out.additive_predictor_covariance_genotyped =
        parameters_.sigma_a2 * relationships_.g_effect - out.additive_pev_genotyped;
    out.additive_predictor_covariance_genotyped = 0.5 *
        (out.additive_predictor_covariance_genotyped +
         out.additive_predictor_covariance_genotyped.transpose());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> pred_eigen(
        out.additive_predictor_covariance_genotyped);
    if (pred_eigen.info() != Eigen::Success ||
        pred_eigen.eigenvalues().minCoeff() < -covariance_tolerance)
        throw std::runtime_error("additive predictor covariance failed PSD validation");
    const Eigen::VectorXd residual = out.lhs * solution - out.rhs;
    const double denominator = out.lhs.norm() * solution.norm() + out.rhs.norm();
    out.diagnostics.normwise_backward_error = residual.norm() /
        std::max(denominator, std::numeric_limits<double>::min());
    out.diagnostics.mme_condition_estimate = conditionEstimateSymmetric(out.lhs, true);
    out.diagnostics.status = classifyRepeatabilitySsNumerics(
        std::max(out.diagnostics.normwise_backward_error,
                 out.diagnostics.selected_solve_backward_error),
        out.diagnostics.mme_condition_estimate);
    if (out.diagnostics.status == RepeatabilitySsNumericStatus::FAILED) {
        out.diagnostics.message = "MME failed numerical acceptance";
    } else if (out.diagnostics.status == RepeatabilitySsNumericStatus::DIAGNOSTIC_ONLY) {
        out.diagnostics.message = "MME is diagnostic-only";
    } else if (out.diagnostics.status == RepeatabilitySsNumericStatus::NUMERICALLY_SENSITIVE) {
        out.diagnostics.message = "MME is numerically sensitive";
    } else {
        out.diagnostics.status = RepeatabilitySsNumericStatus::SUCCESS;
        out.diagnostics.message = "fixed-VC dense MME solved";
    }
    out.diagnostics.benchmark_grade = RepeatabilitySsBenchmarkGrade::FUNCTIONAL;
    return out;
}

RepeatabilitySsMarkerResults RepeatabilitySingleStepModel::backsolve(
    const RepeatabilitySsFit& fit,
    const RepeatabilitySsUncertaintyOptions& options) const {
    if (fit.diagnostics.status == RepeatabilitySsNumericStatus::FAILED ||
        fit.diagnostics.status == RepeatabilitySsNumericStatus::DIAGNOSTIC_ONLY)
        throw std::runtime_error("cannot emit exact uncertainty for failed/diagnostic-only fit");
    if (options.marker_block_size <= 0)
        throw std::invalid_argument("marker_block_size must be > 0");
    const int ng = index_.nGenotyped();
    const int m = relationships_.centered_genotype.cols();
    if (fit.additive_pev_genotyped.rows() != ng ||
        fit.additive_predictor_covariance_genotyped.rows() != ng)
        throw std::invalid_argument("fit does not contain the required genotyped additive covariance blocks");
    if (options.materialize_full_snp_covariance && m > options.max_full_covariance_markers)
        throw std::runtime_error("full SNP covariance exceeds the configured exact marker limit");

    RepeatabilitySsMarkerResults out;
    out.marker_block_size = options.marker_block_size;
    const auto backsolve_start = Clock::now();
    Eigen::LLT<Eigen::MatrixXd> g_factor(relationships_.g_effect);
    if (g_factor.info() != Eigen::Success)
        throw std::runtime_error("G_EFFECT factorization failed during back-solving");
    Eigen::VectorXd additive_genotyped(ng);
    for (int i = 0; i < ng; ++i)
        additive_genotyped(i) = fit.additive_effects(index_.pedigreeIndexForGenotype(i));
    const Eigen::VectorXd q = g_factor.solve(additive_genotyped);
    const Eigen::MatrixXd ginv_m = g_factor.solve(relationships_.centered_genotype);
    if (!q.allFinite() || !ginv_m.allFinite())
        throw std::runtime_error("G_EFFECT solve returned non-finite values");
    out.backsolve_operator = ginv_m.transpose() / relationships_.s_raw;
    out.effect_per_a1 = relationships_.centered_genotype.transpose() * q /
        relationships_.s_raw;
    out.standardized_effect.resize(m);
    out.marker_variance_contribution.resize(m);
    for (int j = 0; j < m; ++j) {
        const double scale = std::sqrt(2.0 * relationships_.frequency_a1(j) *
                                      (1.0 - relationships_.frequency_a1(j)));
        out.standardized_effect(j) = out.effect_per_a1(j) * scale;
        out.marker_variance_contribution(j) = out.standardized_effect(j) *
                                              out.standardized_effect(j);
    }
    const Eigen::VectorXd reconstructed = relationships_.centered_genotype * out.effect_per_a1;
    const Eigen::VectorXd reconstruction_target = relationships_.g_raw * q;
    out.reconstruction_relative_error = (reconstructed - reconstruction_target).norm() /
        std::max(1.0, reconstruction_target.norm());
    out.backsolve_seconds = secondsSince(backsolve_start);

    const auto uncertainty_start = Clock::now();
    out.predictor_variance.resize(m);
    out.prediction_error_variance.resize(m);
    for (int first = 0; first < m; first += options.marker_block_size) {
        const int width = std::min(options.marker_block_size, m - first);
        const Eigen::MatrixXd block = out.backsolve_operator.middleRows(first, width);
        const Eigen::MatrixXd pred_product =
            block * fit.additive_predictor_covariance_genotyped;
        const Eigen::MatrixXd error_product = block * fit.additive_pev_genotyped;
        for (int j = 0; j < width; ++j) {
            out.predictor_variance(first + j) = pred_product.row(j).dot(block.row(j));
            out.prediction_error_variance(first + j) = error_product.row(j).dot(block.row(j));
        }
    }
    if (options.materialize_full_snp_covariance) {
        out.predictor_covariance = out.backsolve_operator *
            fit.additive_predictor_covariance_genotyped * out.backsolve_operator.transpose();
        out.prediction_error_covariance = out.backsolve_operator *
            fit.additive_pev_genotyped * out.backsolve_operator.transpose();
        out.predictor_covariance = 0.5 *
            (out.predictor_covariance + out.predictor_covariance.transpose());
        out.prediction_error_covariance = 0.5 *
            (out.prediction_error_covariance + out.prediction_error_covariance.transpose());
        const double covariance_norm = std::max({1.0, out.predictor_covariance.norm(),
                                                 out.prediction_error_covariance.norm()});
        const double psd_tolerance = 1e-10 * covariance_norm;
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> predictor_eigen(out.predictor_covariance);
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> error_eigen(out.prediction_error_covariance);
        if (predictor_eigen.info() != Eigen::Success || error_eigen.info() != Eigen::Success ||
            predictor_eigen.eigenvalues().minCoeff() < -psd_tolerance ||
            error_eigen.eigenvalues().minCoeff() < -psd_tolerance)
            throw std::runtime_error("materialized SNP covariance failed PSD validation");
    }
    const double variance_scale = std::max({1.0, out.predictor_variance.cwiseAbs().maxCoeff(),
                                            out.prediction_error_variance.cwiseAbs().maxCoeff()});
    const double negative_tolerance = 1e-10 * variance_scale;
    for (int j = 0; j < m; ++j) {
        if (out.predictor_variance(j) < -negative_tolerance ||
            out.prediction_error_variance(j) < -negative_tolerance)
            throw std::runtime_error("SNP covariance has a materially negative diagonal");
        if (out.predictor_variance(j) < 0.0) out.predictor_variance(j) = 0.0;
        if (out.prediction_error_variance(j) < 0.0) out.prediction_error_variance(j) = 0.0;
    }
    out.predictor_sd = out.predictor_variance.array().sqrt();
    out.prediction_error_sd = out.prediction_error_variance.array().sqrt();
    if (options.materialize_full_snp_covariance) {
        const Eigen::MatrixXd prior = parameters_.sigma_a2 * out.backsolve_operator *
            relationships_.g_effect * out.backsolve_operator.transpose();
        out.covariance_decomposition_relative_error =
            (out.predictor_covariance + out.prediction_error_covariance - prior).norm() /
            std::max(1.0, prior.norm());
    } else {
        Eigen::VectorXd prior_diagonal(m);
        for (int first = 0; first < m; first += options.marker_block_size) {
            const int width = std::min(options.marker_block_size, m - first);
            const Eigen::MatrixXd block = out.backsolve_operator.middleRows(first, width);
            const Eigen::MatrixXd product = parameters_.sigma_a2 * block * relationships_.g_effect;
            for (int j = 0; j < width; ++j)
                prior_diagonal(first + j) = product.row(j).dot(block.row(j));
        }
        out.covariance_decomposition_relative_error =
            (out.predictor_variance + out.prediction_error_variance - prior_diagonal).norm() /
            std::max(1.0, prior_diagonal.norm());
    }
    out.uncertainty_seconds = secondsSince(uncertainty_start);
    return out;
}

std::vector<RepeatabilitySsWindowResult> RepeatabilitySingleStepModel::windows(
    const RepeatabilitySsMarkerResults& markers,
    const RepeatabilitySsWindowOptions& options) const {
    if (options.marker_count <= 0 || options.step <= 0)
        throw std::invalid_argument("window marker_count and step must be > 0");
    const int m = relationships_.retained_marker_ids.size();
    if (markers.marker_variance_contribution.size() != m)
        throw std::invalid_argument("marker results do not match the retained marker set");
    const double total = markers.marker_variance_contribution.sum();
    std::vector<RepeatabilitySsWindowResult> out;
    std::unordered_set<std::string> completed_chromosomes;
    int chromosome_begin = 0;
    while (chromosome_begin < m) {
        const std::string& chromosome = relationships_.retained_chromosome[chromosome_begin];
        if (completed_chromosomes.count(chromosome) != 0)
            throw std::runtime_error("retained marker chromosome blocks are not contiguous");
        int chromosome_end = chromosome_begin + 1;
        while (chromosome_end < m &&
               relationships_.retained_chromosome[chromosome_end] ==
               relationships_.retained_chromosome[chromosome_begin]) {
            if (relationships_.retained_position[chromosome_end] <
                relationships_.retained_position[chromosome_end - 1])
                throw std::runtime_error("marker positions are not ordered within chromosome");
            ++chromosome_end;
        }
        for (int first = chromosome_begin; first < chromosome_end; first += options.step) {
            const int last = std::min(chromosome_end, first + options.marker_count);
            RepeatabilitySsWindowResult window;
            window.chromosome = relationships_.retained_chromosome[first];
            window.start = relationships_.retained_position[first];
            window.end = relationships_.retained_position[last - 1];
            window.n_markers = last - first;
            window.variance_contribution =
                markers.marker_variance_contribution.segment(first, last - first).sum();
            window.variance_percent = total > 0.0 ? 100.0 * window.variance_contribution / total : 0.0;
            if (!(total > 0.0)) window.status = "ZERO_TOTAL_MARKER_VARIANCE";
            out.push_back(window);
        }
        completed_chromosomes.insert(chromosome);
        chromosome_begin = chromosome_end;
    }
    return out;
}

const char* toString(RepeatabilitySsNumericStatus status) {
    switch (status) {
        case RepeatabilitySsNumericStatus::SUCCESS: return "SUCCESS";
        case RepeatabilitySsNumericStatus::NUMERICALLY_SENSITIVE: return "NUMERICALLY_SENSITIVE";
        case RepeatabilitySsNumericStatus::DIAGNOSTIC_ONLY: return "DIAGNOSTIC_ONLY";
        case RepeatabilitySsNumericStatus::FAILED: return "FAILED";
    }
    return "FAILED";
}

const char* toString(RepeatabilitySsBenchmarkGrade grade) {
    switch (grade) {
        case RepeatabilitySsBenchmarkGrade::NONE: return "NONE";
        case RepeatabilitySsBenchmarkGrade::FUNCTIONAL: return "FUNCTIONAL";
        case RepeatabilitySsBenchmarkGrade::REFERENCE_PARITY: return "REFERENCE_PARITY";
        case RepeatabilitySsBenchmarkGrade::HIGH_PRECISION_REFERENCE: return "HIGH_PRECISION_REFERENCE";
    }
    return "NONE";
}

RepeatabilitySsNumericStatus classifyRepeatabilitySsNumerics(
    double normwise_backward_error, double condition_estimate) {
    if (!std::isfinite(normwise_backward_error) || normwise_backward_error < 0.0 ||
        !std::isfinite(condition_estimate) || condition_estimate < 1.0 ||
        normwise_backward_error > 1e-8) {
        return RepeatabilitySsNumericStatus::FAILED;
    }
    if (normwise_backward_error > 1e-10 || condition_estimate > 1e12)
        return RepeatabilitySsNumericStatus::DIAGNOSTIC_ONLY;
    if (condition_estimate > 1e10)
        return RepeatabilitySsNumericStatus::NUMERICALLY_SENSITIVE;
    return RepeatabilitySsNumericStatus::SUCCESS;
}

} // namespace cosmic
