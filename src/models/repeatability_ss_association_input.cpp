#include "models/repeatability_ss_association_input.h"
#include "pheno_reader.h"
#include "input/input_source_reader.h"
#include <set>
#include "plink_reader.h"

#include <cmath>
#include <stdexcept>

namespace cosmic {

RepeatabilitySsAssociationResult runRepeatabilitySsAssociationFromPlink(
    const std::string& prefix, const std::string& phenotype_path,
    const std::string& pedigree_path, int time_column, int phenotype_column,
    bool time_as_covariate, const RepeatabilitySsAssociationOptions& options,
    const RepeatabilitySsPhenotypeColumns& columns) {
    if (columns.trait.empty() && (time_column<1 || phenotype_column<1 || time_column==phenotype_column))
        throw std::invalid_argument("Distinct positive phenotype and time columns are required");
    PlinkReader plink;
    plink.load(prefix);
    PedigreeRelationship pedigree;
    pedigree.load(pedigree_path);
    std::vector<RepeatabilitySsSample> samples;
    for (const auto& record : plink.getFamInfo()) samples.push_back({record.fid,record.iid});
    std::vector<RepeatabilitySsRecord> records;
    auto quantitative = columns.quantitative;
    if (!columns.time.empty()) quantitative.push_back(columns.time);
    if (columns.trait.empty()) {
        PhenoReader pheno;
        const auto input=pheno.loadLongitudinalRecords(phenotype_path,time_column,phenotype_column);
        if (time_as_covariate) quantitative.push_back("time");
        for (const auto& row : input) {
            if (!std::isfinite(row.value) || !std::isfinite(row.time)) continue;
            records.push_back({row.fid,row.iid,row.value,
                time_as_covariate?std::vector<double>{row.time}:std::vector<double>{},
                {},1.,static_cast<std::size_t>(row.line_num)});
        }
    } else {
        const auto table = readTable(phenotype_path,"auto");
        std::set<std::string> used{"FID","IID"};
        const auto select = [&](const std::string& column) {
            requireColumn(table,column,"Repeatability ssGWAS");
            if (!used.insert(column).second)
                throw std::invalid_argument("Duplicate phenotype column role: "+column);
        };
        requireColumn(table,"FID","Repeatability ssGWAS");
        requireColumn(table,"IID","Repeatability ssGWAS");
        select(columns.trait);
        if (!columns.weight.empty()) select(columns.weight);
        for (const auto& column : quantitative) select(column);
        for (const auto& column : columns.categorical) select(column);
        for (const auto& row : table.rows) {
            const auto value = getCell(table,row,columns.trait);
            if (isMissing(value)) continue;
            RepeatabilitySsRecord record;
            record.source_index = &row - table.rows.data() + 2;
            const auto number = [&](const std::string& column) {
                double parsed;
                if (!parseDouble(getCell(table,row,column),parsed) || !std::isfinite(parsed))
                    throw std::invalid_argument("Invalid numeric phenotype field "+column+
                                                " at row "+std::to_string(record.source_index));
                return parsed;
            };
            record.fid = getCell(table,row,"FID");
            record.iid = getCell(table,row,"IID");
            record.phenotype = number(columns.trait);
            record.weight = columns.weight.empty() ? 1. : number(columns.weight);
            if (record.weight <= 0) throw std::invalid_argument("Record weight must be positive");
            for (const auto& column : quantitative) record.quantitative.push_back(number(column));
            for (const auto& column : columns.categorical) {
                auto category = getCell(table,row,column);
                if (isMissing(category)) throw std::invalid_argument("Missing categorical field "+column);
                record.categorical.push_back(std::move(category));
            }
            records.push_back(std::move(record));
        }
    }

    // Preserve the shared pedigree resolver, while refusing an IID-only
    // match that would attach a typed phenotype to a different FAM pair.
    RepeatabilitySsIndexMap index;
    index.build(pedigree.records(),samples,records);
    for (const auto& entry : index.recordMap()) {
        const int g=index.genotypeIndexForPedigree(entry.pedigree_index);
        if (g<0) continue;
        const auto& row=records.at(entry.record_index);
        if (samples[g].fid!=row.fid || samples[g].iid!=row.iid)
            throw std::invalid_argument("Phenotype FID/IID disagrees with typed FAM pair: "+row.fid+"/"+row.iid);
    }

    RepeatabilitySsGenotype genotype;
    for (const auto& bim : plink.getBimInfo()) {
        genotype.chromosome.push_back(bim.chrom);
        genotype.marker_ids.push_back(bim.id);
        genotype.position.push_back(bim.bp_pos);
        genotype.a1.push_back(bim.alt);
        genotype.a2.push_back(bim.ref);
    }
    plink.getSnpBlock(0,plink.getNumSnps(),genotype.dosage_a1);
    return runRepeatabilitySsAssociation(pedigree.records(),samples,records,genotype,
        quantitative,columns.categorical,options);
}

} // namespace cosmic
