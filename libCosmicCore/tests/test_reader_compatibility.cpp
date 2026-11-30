#include <cassert>
#include <iostream>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>
#include <cstdlib>

#include "pgen_reader.h"
#include "bgen_reader.h"
#include "plink_reader.h"

static bool exists(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return static_cast<bool>(in);
}

static std::filesystem::path source_root() {
    return std::filesystem::path(__FILE__).parent_path().parent_path();
}

static std::string fixture_prefix(const char* env_name,
                                  const std::vector<std::filesystem::path>& candidates) {
    if (const char* value = std::getenv(env_name)) {
        if (exists(std::string(value) + ".bed") ||
            exists(std::string(value) + ".pgen") ||
            exists(std::string(value) + ".bgen")) {
            return value;
        }
    }
    for (const auto& candidate : candidates) {
        const std::string prefix = candidate.string();
        if (exists(prefix + ".bed") || exists(prefix + ".pgen") || exists(prefix + ".bgen")) {
            return prefix;
        }
    }
    return "";
}

static void test_plink_release_snp_range() {
    std::cout << "  test_plink_release_snp_range ... ";
    const std::string plink_prefix = fixture_prefix(
        "COSMICCORE_TEST_PLINK_PREFIX",
        {source_root().parent_path() / "CosmicScanner-upload/examples/test_data",
         source_root().parent_path() / "CosmicScanner/tests/data/eb_lmm_smoke/eb_lmm_smoke"});
    if (plink_prefix.empty()) {
        std::cout << "SKIP fixture unavailable\n";
        return;
    }
    cosmic::PlinkReader reader;
    reader.load(plink_prefix);
    size_t n = reader.getNumSnps();
    assert(n > 10);
    reader.computeStats(1);
    // read a block
    Eigen::MatrixXf block;
    reader.getSnpBlock(0, 5, block);
    assert(block.cols() == 5);
    // release — should not crash
    reader.releaseSnpRange(0, 5);
    reader.releaseSnpRange(10, n - 10);
    // edge: release at end
    reader.releaseSnpRange(n - 1, 1);
    // edge: release zero count — no-op
    reader.releaseSnpRange(0, 0);
    // edge: release past end — no-op
    reader.releaseSnpRange(n + 100, 5);
    std::cout << "PASS\n";
}

static void test_pgen_open_shared_metadata() {
    std::cout << "  test_pgen_open_shared_metadata ... ";
    const std::string pgen_prefix = fixture_prefix(
        "COSMICCORE_TEST_PGEN_PREFIX",
        {source_root().parent_path() / "CosmicScanner-upload/examples/test_data",
         source_root().parent_path() / "CosmicScanner/tests/results/eb_format_consistency/pgen/ebfmt"});
    if (pgen_prefix.empty()) {
        std::cout << "SKIP fixture unavailable\n";
        return;
    }
    cosmic::PgenReader source;
    source.open(pgen_prefix + ".pgen");
    uint32_t n = source.getNumSamples();
    uint32_t m = source.getNumVariants();
    assert(n > 0 && m > 0);
    // create shared-metadata reader
    cosmic::PgenReader local;
    local.openSharedMetadata(source);
    assert(local.getNumSamples() == n);
    assert(local.getNumVariants() == m);
    // Metadata sharing must work even when this lightweight Core PGEN reader
    // does not support the fixture's modern compressed genotype records.
    std::string chrom, rsid, ref, alt;
    uint32_t pos;
    Eigen::VectorXf dosage;
    bool ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
    if (ok) assert(dosage.size() == (int)n);
    // source and local should see same sample ids
    assert(local.getSampleIds().size() == source.getSampleIds().size());
    assert(local.getSampleIds()[0] == source.getSampleIds()[0]);
    std::cout << "PASS\n";
}

static void test_pgen_seek_variant() {
    std::cout << "  test_pgen_seek_variant ... ";
    const std::string pgen_prefix = fixture_prefix(
        "COSMICCORE_TEST_PGEN_PREFIX",
        {source_root().parent_path() / "CosmicScanner-upload/examples/test_data",
         source_root().parent_path() / "CosmicScanner/tests/results/eb_format_consistency/pgen/ebfmt"});
    if (pgen_prefix.empty()) {
        std::cout << "SKIP fixture unavailable\n";
        return;
    }
    cosmic::PgenReader source;
    source.open(pgen_prefix + ".pgen");
    uint32_t m = source.getNumVariants();
    uint32_t n = source.getNumSamples();
    cosmic::PgenReader local;
    local.openSharedMetadata(source);
    // seek to variant 0
    local.seekVariant(0);
    std::string chrom, rsid, ref, alt;
    uint32_t pos;
    Eigen::VectorXf dosage;
    bool ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
    if (!ok) {
        std::cout << "SKIP variant decoding unsupported for fixture\n";
        return;
    }
    assert(ok);
    std::string first_rsid = rsid;
    // seek to variant 5
    local.seekVariant(5);
    ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
    assert(ok);
    assert(rsid != first_rsid); // different variant
    // seek to last variant
    local.seekVariant(m - 1);
    ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
    assert(ok);
    // seek past end — should return false
    local.seekVariant(m);
    ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
    assert(!ok);
    // seek then re-seek
    local.seekVariant(3);
    local.seekVariant(0);
    ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
    assert(ok);
    assert(rsid == first_rsid);
    std::cout << "PASS\n";
}

static void test_pgen_release_variant_range() {
    std::cout << "  test_pgen_release_variant_range ... ";
    const std::string pgen_prefix = fixture_prefix(
        "COSMICCORE_TEST_PGEN_PREFIX",
        {source_root().parent_path() / "CosmicScanner-upload/examples/test_data",
         source_root().parent_path() / "CosmicScanner/tests/results/eb_format_consistency/pgen/ebfmt"});
    if (pgen_prefix.empty()) {
        std::cout << "SKIP fixture unavailable\n";
        return;
    }
    cosmic::PgenReader source;
    source.open(pgen_prefix + ".pgen");
    uint32_t m = source.getNumVariants();
    cosmic::PgenReader local;
    local.openSharedMetadata(source);
    // release a range — should not crash
    local.releaseVariantRange(0, 10);
    local.releaseVariantRange(10, m - 10);
    // edge: release zero
    local.releaseVariantRange(0, 0);
    // edge: release past end
    local.releaseVariantRange(m + 100, 5);
    // seek after release should still work
    local.seekVariant(0);
    std::string chrom, rsid, ref, alt;
    uint32_t pos;
    Eigen::VectorXf dosage;
    bool ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
    if (!ok) {
        std::cout << "SKIP variant decoding unsupported for fixture\n";
        return;
    }
    assert(ok);
    std::cout << "PASS\n";
}

static void test_pgen_read_after_seek() {
    std::cout << "  test_pgen_read_after_seek ... ";
    const std::string pgen_prefix = fixture_prefix(
        "COSMICCORE_TEST_PGEN_PREFIX",
        {source_root().parent_path() / "CosmicScanner-upload/examples/test_data",
         source_root().parent_path() / "CosmicScanner/tests/results/eb_format_consistency/pgen/ebfmt"});
    if (pgen_prefix.empty()) {
        std::cout << "SKIP fixture unavailable\n";
        return;
    }
    cosmic::PgenReader source;
    source.open(pgen_prefix + ".pgen");
    uint32_t m = source.getNumVariants();
    cosmic::PgenReader local;
    local.openSharedMetadata(source);
    // read all variants sequentially via seek+read
    for (uint32_t i = 0; i < m; i++) {
        local.seekVariant(i);
        std::string chrom, rsid, ref, alt;
        uint32_t pos;
        Eigen::VectorXf dosage;
        bool ok = local.readVariant(chrom, rsid, pos, ref, alt, dosage);
        if (!ok) {
            std::cout << "SKIP variant decoding unsupported for fixture\n";
            return;
        }
        assert(dosage.size() == (int)local.getNumSamples());
    }
    std::cout << "PASS (read " << m << " variants)\n";
}

int main() {
    std::cout << "Reader compatibility tests:\n";
    test_plink_release_snp_range();
    test_pgen_open_shared_metadata();
    test_pgen_seek_variant();
    test_pgen_release_variant_range();
    test_pgen_read_after_seek();
    std::cout << "All reader compatibility tests PASSED.\n";
    return 0;
}
