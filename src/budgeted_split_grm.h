#pragma once
#include "grm_builder.h"
#include "loco_cache_policy.h"
#include "loco_raw_chromosome.h"
#include "loco_matrix_cache.h"
#include <memory>
#include <iostream>
#include <type_traits>
namespace cosmic { namespace detail {
struct BudgetedSplitGrm : GrmBuilder::SplitGrmResult {
    std::shared_ptr<LocoMatrixCache> spool;
    BudgetedSplitGrm()=default;
    explicit BudgetedSplitGrm(GrmBuilder::SplitGrmResult&& value)
        :GrmBuilder::SplitGrmResult(std::move(value)){}
    Eigen::MatrixXd chromosomeRaw(size_t index) const {
        return spool ? spool->load(chrom_labels.at(index)) : per_chrom_raw.at(index);
    }
};
template<class Reader>
BudgetedSplitGrm budgeted_split_grm(const GrmBuilder::Options& options,Reader& reader,
    const std::set<std::string>& chromosomes,double budget_mib,
    const std::vector<int>& keep={}) {
    const size_t n=keep.empty() ? size_t(reader.getNumSamples()) : keep.size();
    auto split=[&](const GrmBuilder::Options& opt,const std::set<std::string>& labels) {
        GrmBuilder builder(opt);
        if constexpr(std::is_same_v<std::remove_cv_t<Reader>,PlinkReader>) {
            if(!keep.empty())throw std::invalid_argument("BED split expects full-sample matrices");
            return builder.computeSplit(reader,labels);
        } else return builder.computeSplit(reader,labels,keep);
    };
    if(chromosomes.empty() || cache_loco_grms(n,2*chromosomes.size(),budget_mib))
        return BudgetedSplitGrm(split(options,chromosomes));
    if(!options.pop_class_file.empty())
        throw std::runtime_error("Budgeted split GRM does not support population-specific scaling");
    BudgetedSplitGrm result(split(options,{}));
    result.chrom_labels.assign(chromosomes.begin(),chromosomes.end());
    result.per_chrom_raw.resize(chromosomes.size()); // Metadata compatibility; matrices live in spool.
    result.per_chrom_snp_count.resize(chromosomes.size());
    result.per_chrom_sum_2pq.resize(chromosomes.size());
    result.spool=std::make_shared<LocoMatrixCache>(budget_mib);
    Eigen::MatrixXd raw=Eigen::MatrixXd::Zero(n,n);
    long long selected_count=0;
    size_t i=0;
    for(const auto& chrom:chromosomes) {
        auto opt=options;opt.chrom_filter=chrom;
        auto one=split(opt,std::set<std::string>{chrom});
        const auto& matrix=one.per_chrom_raw.at(0);
        raw+=matrix;
        result.spool->add(chrom,matrix);
        result.per_chrom_snp_count[i]=one.per_chrom_snp_count.at(0);
        result.per_chrom_sum_2pq[i]=one.per_chrom_sum_2pq.at(0);
        selected_count+=result.per_chrom_snp_count[i];
        result.bgen_qc_candidates+=one.bgen_qc_candidates;
        result.bgen_qc_rejected_missing+=one.bgen_qc_rejected_missing;
        result.bgen_qc_missing_warnings+=one.bgen_qc_missing_warnings;
        result.bgen_qc_rejected_maf+=one.bgen_qc_rejected_maf;
        result.bgen_qc_rejected_info+=one.bgen_qc_rejected_info;
        result.bgen_qc_info_warnings+=one.bgen_qc_info_warnings;
        result.bgen_qc_entropy_warnings+=one.bgen_qc_entropy_warnings;
        ++i;
    }
    // Packed readers assemble the full split in chromosome order when all
    // accepted markers are covered. Sequential text retains its SNP-order sum.
    if constexpr(!std::is_base_of_v<SequentialGenotypeMatrix,std::remove_cv_t<Reader>>) {
        if(selected_count==result.global_snp_count) {
            const double scale=(options.algorithm==0 || options.algorithm==3)
                ? double(result.global_snp_count) : options.algorithm==2
                ? raw.trace()/double(n) : result.global_sum_2pq;
            if(scale>0)raw/=scale;
            result.global=std::move(raw);
        }
    }
    std::cout<<"LOCO split: budgeted sequential chromosome spool ("<<budget_mib<<" MiB).\n";
    return result;
}
} }
