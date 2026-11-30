#pragma once

#include "models/repeatability_ss_reml.h"
#include <iosfwd>
#include <optional>
#include <map>

namespace cosmic {

enum class RepeatabilitySsVcMode { FixedReference, ExperimentalReml, ExperimentalLocoReml };

enum class RepeatabilitySsScanCovariance { Loco, FullH };

struct RepeatabilitySsAssociationOptions {
    RepeatabilitySsFixedVc parameters;
    RepeatabilitySsVcMode mode = RepeatabilitySsVcMode::FixedReference;
    RepeatabilitySsRemlOptions reml;
    int marker_block_size = 64;
    std::vector<std::string> chromosomes;
    bool retain_failed_nulls = false;
    RepeatabilitySsScanCovariance scan_covariance = RepeatabilitySsScanCovariance::Loco;
};

struct RepeatabilitySsAssociationStatistics {
    double beta, se, z, p, u, information;
};

struct RepeatabilitySsAssociationRow {
    std::string chromosome, marker_id, a1, a2, status;
    long long position = 0;
    int animals = 0, records = 0;
    std::optional<double> frequency_a1;
    std::optional<RepeatabilitySsAssociationStatistics> statistics;
};

struct RepeatabilitySsChromosomeResult {
    RepeatabilitySsFixedVc parameters;
    std::optional<RepeatabilitySsRemlResult> null_fit;
    std::string status = "OK";
    int background_markers = 0;
    double s_raw = 0, construction_seconds = 0;
};

struct RepeatabilitySsAssociationResult {
    RepeatabilitySsVcMode mode;
    RepeatabilitySsFixedVc parameters;
    std::optional<RepeatabilitySsRemlResult> null_fit;
    std::vector<RepeatabilitySsAssociationRow> markers;
    int incomplete_background_markers = 0;
    std::map<std::string, RepeatabilitySsChromosomeResult> chromosomes;
    RepeatabilitySsScanCovariance scan_covariance = RepeatabilitySsScanCovariance::Loco;
};

// Genotype rows follow samples. Input marker annotations must be complete.
// Records must already pass phenotype/covariate QC. NaN dosage is missing.
// Global input and background errors throw. Null-fit failures throw unless
// retain_failed_nulls is set, in which case affected marker rows are refused.
RepeatabilitySsAssociationResult runRepeatabilitySsAssociation(
    const std::vector<PedigreeRecord>& pedigree,
    const std::vector<RepeatabilitySsSample>& samples,
    const std::vector<RepeatabilitySsRecord>& records,
    const RepeatabilitySsGenotype& genotype,
    const std::vector<std::string>& quantitative_names,
    const std::vector<std::string>& categorical_names,
    const RepeatabilitySsAssociationOptions& options);

// P and LOG10P are reserved for the fixed-VC reference. Experimental
// estimated-VC tail areas are emitted only in P_DIAGNOSTIC.
void writeRepeatabilitySsAssociationTsv(
    std::ostream& output, const RepeatabilitySsAssociationResult& result);

} // namespace cosmic
