#pragma once

#include <string>
#include <vector>

#include "models/repeatability_single_step_model.h"

namespace cosmic {

struct RepeatabilitySsOutputOptions {
    std::string prefix;
    std::string software_version = "2.0.0";
    RepeatabilitySsWindowOptions window;
    std::string uncertainty_method = "exact_selected_mme_inverse";
};

struct RepeatabilitySsOutputArtifacts {
    std::string effects_path;
    std::string windows_path;
    std::string metadata_path;
    double output_seconds = 0.0;
};

RepeatabilitySsOutputArtifacts writeRepeatabilitySsResults(
    const RepeatabilitySsOutputOptions& options,
    const RepeatabilitySsIndexMap& index,
    const RepeatabilitySsRelationships& relationships,
    const RepeatabilitySsFit& fit,
    const RepeatabilitySsMarkerResults& markers,
    const std::vector<RepeatabilitySsWindowResult>& windows);

} // namespace cosmic
