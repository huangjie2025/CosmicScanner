#pragma once

#include "models/repeatability_ss_association.h"

namespace cosmic {

struct RepeatabilitySsPhenotypeColumns {
    std::string trait, time, weight;
    std::vector<std::string> quantitative, categorical;
};

// Internal adapter for PLINK and longitudinal FID IID TIME VALUE input.
// Phenotype column indices are one-based after FID and IID.
RepeatabilitySsAssociationResult runRepeatabilitySsAssociationFromPlink(
    const std::string& prefix, const std::string& phenotype_path,
    const std::string& pedigree_path, int time_column, int phenotype_column,
    bool time_as_covariate, const RepeatabilitySsAssociationOptions& options,
    const RepeatabilitySsPhenotypeColumns& columns = {});

} // namespace cosmic
