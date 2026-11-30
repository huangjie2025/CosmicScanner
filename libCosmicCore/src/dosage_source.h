#pragma once
#include <Eigen/Dense>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace cosmic {
using DosageMatrix = Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::ColMajor>;
using DosageMask = Eigen::Matrix<std::uint8_t,Eigen::Dynamic,Eigen::Dynamic,Eigen::ColMajor>;
struct DosageSourceMetadata {
    std::vector<std::string> sample_ids, variant_ids;
    std::string sha256, encoding_axis = "original anonymous supplied dosage axis; REF/ALT unknown";
};
struct DosageSampleMapping { std::vector<std::size_t> source_indices; };
struct DosageVariantMapping { std::vector<std::size_t> source_indices; };
struct DosageBlock {
    DosageMatrix values;
    DosageMask missing;
    DosageSampleMapping samples;
    DosageVariantMapping variants;
};
std::string dosageFileSha256(const std::string& path);
std::size_t checkedDosageElements(std::size_t rows,std::size_t cols,std::size_t budget);
std::vector<std::size_t> dosageMapIds(const std::vector<std::string>& available,
                                    const std::vector<std::string>& requested);
class DosageSource {
public:
    virtual ~DosageSource() = default;
    virtual const DosageSourceMetadata& metadata() const = 0;
    virtual DosageBlock readBlock(std::size_t first,std::size_t count,
                                 const DosageSampleMapping* samples=nullptr) const = 0;
};
class CsvDosageSource final : public DosageSource {
public:
    explicit CsvDosageSource(const std::string& path,const std::string& expected_sha256,
                             std::size_t block_budget=256ULL*1024*1024);
    ~CsvDosageSource() override;
    CsvDosageSource(const CsvDosageSource&) = delete;
    CsvDosageSource& operator=(const CsvDosageSource&) = delete;
    const DosageSourceMetadata& metadata() const override { return metadata_; }
    DosageBlock readBlock(std::size_t first,std::size_t count,
                         const DosageSampleMapping* samples=nullptr) const override;
private:
    DosageSourceMetadata metadata_;
    std::unique_ptr<FILE,decltype(&std::fclose)> spool_{nullptr,&std::fclose};
    std::size_t budget_, row_bytes_=0;
    mutable std::mutex mutex_;
};
struct DosageStatistics {
    std::vector<double> means, inv_stds, allele_frequencies;
    double sum2pq=0.0;
    DosageVariantMapping grm_markers, effect_markers;
};
DosageStatistics computeDosageStatistics(const DosageSource& source,std::size_t block_size=128);
DosageMatrix computeDosageGrm(const DosageSource& source,const DosageStatistics& stats,
                             std::size_t block_size=128);
Eigen::VectorXd dosageStandardizedTranspose(const DosageSource& source,const DosageStatistics& stats,
                                           const Eigen::VectorXd& q,const DosageSampleMapping& samples,
                                           std::size_t block_size=128);
}
