#include "models/repeatability_ss_association.h"
#include "models/repeatability_ss_conditional.h"
#include "models/repeatability_subject_covariance.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace cosmic {
namespace {

void validateGenotype(const RepeatabilitySsGenotype& g, std::size_t samples) {
    const auto m=g.marker_ids.size();
    if (!m || g.dosage_a1.rows()!=static_cast<Eigen::Index>(samples) ||
        g.dosage_a1.cols()!=static_cast<Eigen::Index>(m) || g.chromosome.size()!=m ||
        g.position.size()!=m || g.a1.size()!=m || g.a2.size()!=m)
        throw std::invalid_argument("Association genotype dimensions or BIM annotations are incomplete");
    std::set<std::string> ids;
    for (std::size_t j=0;j<m;++j) {
        for (const auto* field : {&g.marker_ids[j],&g.chromosome[j],&g.a1[j],&g.a2[j]})
            if (field->empty() || field->find_first_of("\t\r\n")!=std::string::npos)
                throw std::invalid_argument("Invalid BIM annotation");
        if (!ids.insert(g.marker_ids[j]).second || g.a1[j]==g.a2[j] || g.position[j]<=0)
            throw std::invalid_argument("Invalid or duplicate BIM marker: "+g.marker_ids[j]);
        for (Eigen::Index i=0;i<g.dosage_a1.rows();++i) {
            const double value=g.dosage_a1(i,j);
            if (!std::isnan(value) && (!std::isfinite(value) || value<0 || value>2))
                throw std::invalid_argument("Invalid BIM_A1 dosage: "+g.marker_ids[j]);
        }
    }
}

} // namespace

RepeatabilitySsAssociationResult runRepeatabilitySsAssociation(
    const std::vector<PedigreeRecord>& pedigree,
    const std::vector<RepeatabilitySsSample>& samples,
    const std::vector<RepeatabilitySsRecord>& records,
    const RepeatabilitySsGenotype& genotype,
    const std::vector<std::string>& quantitative_names,
    const std::vector<std::string>& categorical_names,
    const RepeatabilitySsAssociationOptions& options) {
    if (options.marker_block_size<1) throw std::invalid_argument("Marker block size must be positive");
    validateGenotype(genotype,samples.size());
    auto chromosomes=repeatabilitySsChromosomes(genotype);
    const bool full_scan = options.scan_covariance == RepeatabilitySsScanCovariance::FullH;
    const bool loco_vc = options.mode == RepeatabilitySsVcMode::ExperimentalLocoReml;
    if ((!full_scan || loco_vc) && chromosomes.size()<2) throw std::invalid_argument("LOCO requires at least two chromosomes");

    if (!options.chromosomes.empty()) {
        std::set<std::string> requested;
        for (const auto& chromosome : options.chromosomes)
            if (std::find(chromosomes.begin(), chromosomes.end(), chromosome)==chromosomes.end() ||
                !requested.insert(chromosome).second)
                throw std::invalid_argument("Unknown or duplicate scan chromosome: "+chromosome);
        chromosomes.assign(requested.begin(),requested.end());
    }
    RepeatabilitySsIndexMap index;
    index.build(pedigree,samples,records);
    std::vector<RepeatabilitySsRecord> typed_records;
    for (const auto& entry : index.recordMap())
        if (index.genotypeIndexForPedigree(entry.pedigree_index)>=0)
            typed_records.push_back(records.at(entry.record_index));
    if (typed_records.empty()) throw std::invalid_argument("No typed phenotype records");
    RepeatabilitySsAssociationResult result{options.mode,options.parameters,std::nullopt,{},0};
    result.scan_covariance = options.scan_covariance;
    // The existing relationship builder skips all-missing columns. Disable
    // any incomplete marker in the background only, retaining its raw dosage
    // for its own chromosome's marker test.
    auto background=genotype;
    for (Eigen::Index j=0;j<background.dosage_a1.cols();++j)
        if (!background.dosage_a1.col(j).allFinite()) {
            ++result.incomplete_background_markers;
            background.dosage_a1.col(j).setConstant(std::numeric_limits<double>::quiet_NaN());
        }


    const auto full_index = index;
    std::optional<RepeatabilitySsDesign> null_design;
    if (options.mode != RepeatabilitySsVcMode::FixedReference)
        null_design = buildRepeatabilitySsDesign(full_index,records,quantitative_names,categorical_names,false);
    const auto fit = [&](const RepeatabilitySsRelationships& relationship) {
        const auto& initial = options.parameters;
        return fitRepeatabilitySsReml(full_index,*null_design,relationship,
            {initial.sigma_a2,initial.sigma_pe2,initial.sigma_e2},options.reml);
    };
    const auto accept = [&](const RepeatabilitySsRemlResult& estimate, RepeatabilitySsFixedVc& parameters) {
        if (estimate.status != RepeatabilitySsRemlStatus::CONVERGED) {
            if (!options.retain_failed_nulls)
                throw std::runtime_error(std::string("Experimental REML null refused: ")+
                    toString(estimate.status)+": "+estimate.message);
            return false;
        }
        parameters.sigma_a2 = estimate.parameters.sigma_a2;
        parameters.sigma_pe2 = estimate.parameters.sigma_pe2;
        parameters.sigma_e2 = estimate.parameters.sigma_e2;
        return true;
    };
    std::optional<RepeatabilitySsRelationships> full_relationship;
    if (full_scan || options.mode == RepeatabilitySsVcMode::ExperimentalReml)
        full_relationship = buildRepeatabilitySsRelationships(full_index,background,options.parameters);
    bool full_fit_ok = true;
    if (options.mode == RepeatabilitySsVcMode::ExperimentalReml) {
        result.null_fit = fit(*full_relationship);
        full_fit_ok = accept(*result.null_fit,result.parameters);
        null_design.reset();
    }

    if (!full_scan) full_relationship.reset();
    index.build(pedigree,samples,typed_records);
    const auto design=buildRepeatabilitySsDesign(index,typed_records,quantitative_names,categorical_names,false);
    if (design.y.size()<=design.x.cols())
        throw std::invalid_argument("Insufficient typed records after fitting covariates");
    std::vector<int> genotype_rows, records_per_genotype(samples.size());
    for (const auto& entry : index.recordMap()) {
        const int g = index.genotypeIndexForPedigree(entry.pedigree_index);
        genotype_rows.push_back(g);
        ++records_per_genotype[g];
    }
    std::vector<int> observed_genotypes;
    for (int g=0;g<static_cast<int>(samples.size());++g)
        if (records_per_genotype[g]>0) observed_genotypes.push_back(g);

    std::map<std::string,std::vector<int>> chromosome_markers;
    for (int j=0;j<static_cast<int>(genotype.marker_ids.size());++j)
        chromosome_markers[genotype.chromosome[j]].push_back(j);
    // With shared VC and H, group all requested SNPs together so complete
    // markers share one compressed GLS factorization across chromosomes.
    auto scopes = chromosomes;
    if (full_scan && !loco_vc) scopes = {""};
    result.markers.resize(genotype.marker_ids.size());
    for (const auto& scope : scopes) {
        std::optional<RepeatabilitySsLocoPartition> partition;
        if (!full_scan || loco_vc)
            partition = buildRepeatabilitySsLocoPartition(index,background,options.parameters,scope);
        const auto& relationship = full_scan ? *full_relationship : partition->relationships;
        const auto scan_chromosomes = scope.empty() ? chromosomes : std::vector<std::string>{scope};
        auto vc = result.parameters;
        bool fit_ok = full_fit_ok;
        std::optional<RepeatabilitySsRemlResult> fit_result;
        if (loco_vc) {
            fit_result = fit(partition->relationships);
            fit_ok = accept(*fit_result,vc);
        }
        std::map<std::vector<int>,std::vector<int>> groups;
        for (const auto& chromosome : scan_chromosomes) {
            auto& summary = result.chromosomes[chromosome];
            summary.parameters = vc;
            summary.null_fit = std::move(fit_result);
            summary.background_markers = relationship.retained_marker_indices.size();
            summary.s_raw = relationship.s_raw;
            summary.construction_seconds = !full_scan || chromosome==chromosomes.front()
                ? relationship.construction_seconds : 0.;
            if (!fit_ok) summary.status = "REML_REFUSED";
            for (int j : chromosome_markers.at(chromosome)) {
                auto& row=result.markers[j];
                row={chromosome,genotype.marker_ids[j],genotype.a1[j],genotype.a2[j],
                     "NON_ESTIMABLE",genotype.position[j],0,0,std::nullopt,std::nullopt};
                std::vector<int> missing;
                double sum=0;
                for (int g : observed_genotypes) {
                    const double dose = genotype.dosage_a1(g,j);
                    if (std::isfinite(dose)) {
                        ++row.animals;
                        row.records += records_per_genotype[g];
                        sum += dose;
                    } else missing.push_back(g);
                }
                if (row.animals>0) row.frequency_a1=sum/(2.*row.animals);
                if (!fit_ok) { row.status = summary.status; continue; }
                if (row.records<=design.x.cols()) {
                    row.status="INSUFFICIENT_RECORDS";
                    continue;
                }
                groups[std::move(missing)].push_back(j);
            }
        }
        for (const auto& [missing,markers] : groups) {
            std::vector<int> keep;
            const std::vector<int>* subset = nullptr;
            if (!missing.empty()) {
                std::vector<bool> excluded(samples.size(),false);
                for (int g : missing) excluded[g]=true;
                for (int r=0;r<index.nRecords();++r)
                    if (!excluded[genotype_rows[r]]) keep.push_back(r);
                subset=&keep;
            }
            const RepeatabilitySubjectData data(index,design,subset);
            const Eigen::Index q = data.means.rows();
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> within(data.within);
            std::optional<RepeatabilitySsConditional> model;
            Eigen::MatrixXd combined(q+data.p+1,data.p+1);
            try {
                if (within.info()!=Eigen::Success ||
                    within.eigenvalues().minCoeff() < -1e-12*std::max(1.,within.eigenvalues().maxCoeff()))
                    throw std::invalid_argument("Invalid within-subject cross-product");
                combined.topRows(q) = data.means;
                combined.bottomRows(data.p+1) =
                    within.eigenvalues().cwiseMax(0.).cwiseSqrt().asDiagonal()*within.eigenvectors().transpose();
                Eigen::MatrixXd covariance = Eigen::MatrixXd::Zero(combined.rows(),combined.rows());
                covariance.topLeftCorner(q,q) = vc.sigma_a2*data.additive(relationship.h);
                covariance.diagonal().head(q).array() += vc.sigma_pe2*data.weight.array();
                covariance.diagonal().array() += vc.sigma_e2;
                model.emplace(covariance,combined.leftCols(data.p));
            } catch (const std::invalid_argument&) {
                for (int j : markers) result.markers[j].status="INVALID_SUBSET_DESIGN_OR_COVARIANCE";
                continue;
            }
            for (std::size_t start=0;start<markers.size();start+=options.marker_block_size) {
                const auto width=std::min<std::size_t>(options.marker_block_size,markers.size()-start);
                Eigen::MatrixXd dosage = Eigen::MatrixXd::Zero(combined.rows(),width);
                for (Eigen::Index i=0;i<q;++i) {
                    const int g = index.genotypeIndexForPedigree(data.animals[i]);
                    const double sw = std::sqrt(data.weight(i));
                    for (std::size_t j=0;j<width;++j)
                        dosage(i,j)=sw*genotype.dosage_a1(g,markers[start+j]);
                }
                const auto estimates=model->scan(combined.rightCols(1),dosage);
                for (std::size_t j=0;j<width;++j) {
                    auto& row=result.markers[markers[start+j]];
                    const auto& e=estimates[j];
                    if (!e.estimable) continue;
                    const double se=std::sqrt(e.variance);
                    const double z=e.score/std::sqrt(e.information);
                    if (!std::isfinite(e.effect) || !std::isfinite(se) || !(se>0) || !std::isfinite(z)) {
                        row.status="NUMERICAL_FAILURE";
                        continue;
                    }
                    const double p=std::erfc(std::abs(z)/std::sqrt(2.));
                    row.statistics=RepeatabilitySsAssociationStatistics{
                        e.effect,se,z,p,e.score,e.information};
                    row.status=p>0?"OK":"P_UNDERFLOW";
                }
            }
        }
    }
    result.markers.erase(std::remove_if(result.markers.begin(),result.markers.end(),
        [](const auto& row) { return row.marker_id.empty(); }),result.markers.end());
    return result;
}

void writeRepeatabilitySsAssociationTsv(std::ostream& out,const RepeatabilitySsAssociationResult& result) {
    const bool fixed=result.mode==RepeatabilitySsVcMode::FixedReference;
    const auto flags=out.flags();
    const auto precision=out.precision();
    out<<std::defaultfloat<<std::setprecision(17)
       <<"CHR\tSNP\tBP\tA1\tA2\tFREQ\tN\tBETA\tSE\tP\tLOG10P\tZ\tN_RECORDS\tU\tINFO\tSTATUS"
         "\tVC_SOURCE\tP_INTERPRETATION\tVC_A\tVC_PE\tVC_E\tN_INCOMPLETE_BACKGROUND_MARKERS"
         "\tNULL_STATUS\tNULL_ITERATIONS\tMODEL_STATUS\tP_DIAGNOSTIC\tVC_G\tREML_STATUS\tREML_ITERATIONS\tLOCO_STATUS\tSCAN_COV\n";
    const auto number = [](double value) {
        std::ostringstream stream;
        stream << std::setprecision(17) << value;
        return stream.str();
    };
    for (const auto& row : result.markers) {
        const auto& chr = result.chromosomes.at(row.chromosome);
        const auto& null_fit = chr.null_fit ? chr.null_fit : result.null_fit;
        const auto& parameters = chr.parameters;
        const auto status = null_fit ? toString(null_fit->status) : "NOT_RUN";
        const auto iterations = null_fit ? std::to_string(null_fit->iterations) : "NA";
        const auto vg = chr.status == "OK" ? number(parameters.sigma_a2) : "NA";
        const auto vpe = chr.status == "OK" ? number(parameters.sigma_pe2) : "NA";
        const auto ve = chr.status == "OK" ? number(parameters.sigma_e2) : "NA";
        out<<row.chromosome<<'\t'<<row.marker_id<<'\t'<<row.position<<'\t'<<row.a1<<'\t'<<row.a2<<'\t';
        if (row.frequency_a1) out<<*row.frequency_a1;
        else out<<"NA";
        out<<'\t'<<row.animals;
        if (row.statistics) {
            const auto& s=*row.statistics;
            out<<'\t'<<s.beta<<'\t'<<s.se<<'\t';
            if (fixed && s.p>0) out<<s.p<<'\t'<<-std::log10(s.p);
            else out<<"NA\tNA";
            out<<'\t'<<s.z<<'\t'<<row.records<<'\t'<<s.u<<'\t'<<s.information;
        } else {
            out<<"\tNA\tNA\tNA\tNA\tNA\t"<<row.records<<"\tNA\tNA";
        }
        out<<'\t'<<row.status<<'\t'<<(fixed?"FIXED_REFERENCE":result.mode == RepeatabilitySsVcMode::ExperimentalLocoReml ?
               "EXPERIMENTAL_REML_LOCO_NULL" : "EXPERIMENTAL_REML_FULL_G_NULL")
           <<'\t'<<(fixed?"CONDITIONAL_ON_SUPPLIED_VC":"UNCALIBRATED_PLUGIN_DIAGNOSTIC")
           <<'\t'<<vg<<'\t'<<vpe<<'\t'<<ve<<'\t'<<result.incomplete_background_markers
           <<'\t'<<status<<'\t'<<iterations
           <<'\t'<<(chr.status != "OK" ? "REFUSED" : fixed ? "FIXED_REFERENCE" : "EXPERIMENTAL")<<'\t';
        if (!fixed && row.statistics && row.statistics->p>0) out<<row.statistics->p;
        else out<<"NA";
        out<<'\t'<<vg<<'\t'<<status<<'\t'<<iterations<<'\t'<<chr.status<<'\t'
           <<(result.scan_covariance==RepeatabilitySsScanCovariance::FullH?"FULL_H":"LOCO")<<'\n';
    }
    out.flags(flags);
    out.precision(precision);
    if (!out) throw std::runtime_error("Could not write Repeatability ssGWAS association TSV");
}

} // namespace cosmic
