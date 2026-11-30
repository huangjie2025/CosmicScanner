#pragma once
#include "grm_builder.h"
#include <type_traits>
namespace cosmic { namespace detail {
template<class Reader>
GrmBuilder::SplitGrmResult raw_loco_chromosome(
    const GrmBuilder::Options& options, Reader& reader, const std::string& chromosome,
    const std::vector<int>& keep = {}) {
    auto selected=options;
    selected.chrom_filter=chromosome;
    GrmBuilder builder(selected);
    GrmBuilder::SplitGrmResult result;
    if constexpr(std::is_same_v<std::remove_cv_t<Reader>,PlinkReader>) {
        if(!keep.empty())throw std::invalid_argument("BED raw LOCO builder expects full-sample matrices");
        result=builder.computeSplit(reader,std::set<std::string>{chromosome});
    } else result=builder.computeSplit(reader,std::set<std::string>{chromosome},keep);
    result.global.resize(0,0);
    return result;
}
} }
