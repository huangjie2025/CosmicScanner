#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <filesystem>
#include <string>

#include "bgen_reader.h"

static bool exists(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return static_cast<bool>(in);
}

static std::string layout2_fixture_path() {
    if (const char* value = std::getenv("COSMICCORE_TEST_BGEN")) {
        if (exists(value)) return value;
    }
    const auto source_root = std::filesystem::path(__FILE__).parent_path().parent_path();
    const auto sibling = source_root.parent_path() / "CosmicScanner-upload/examples/test_data.bgen";
    if (exists(sibling.string())) return sibling.string();
    return "";
}

static void test_layout2_metadata_and_seek() {
    const std::string fixture = layout2_fixture_path();
    if (fixture.empty()) {
        std::cout << "  test_layout2_metadata_and_seek ... SKIP fixture unavailable\n";
        return;
    }
    std::cout << "  test_layout2_metadata_and_seek ... ";
    cosmic::BgenReader reader;
    reader.open(fixture);
    assert(reader.initialize() == 120);
    assert(reader.getNumSamples() == 120);
    assert(reader.getNumVariants() == 240);
    assert(reader.getSampleIds().size() == 120);
    assert(reader.getSampleIds()[0] == "SYN_SYN001");
    reader.loadVariantInfo();
    assert(reader.getVariants().size() == 240);
    assert(reader.getVariants()[0].rsid == "rs1");
    assert(reader.getVariants()[0].chrom == "1");
    assert(reader.getVariants()[0].pos == 1000);
    assert(reader.getVariants()[0].alleles.size() == 2);

    std::string chrom, rsid, a1, a2;
    uint32_t pos = 0;
    Eigen::VectorXf dosage;
    reader.seekVariant(0);
    assert(reader.readVariant(chrom, rsid, pos, a1, a2, dosage));
    assert(rsid == "rs1");
    assert(dosage.size() == 120);
    assert(std::isfinite(dosage[0]));
    assert(dosage[0] >= 0.0f && dosage[0] <= 2.0f);

    reader.seekVariant(120);
    assert(reader.readVariant(chrom, rsid, pos, a1, a2, dosage));
    assert(rsid == "rs121");

    reader.seekVariant(239);
    assert(reader.readVariant(chrom, rsid, pos, a1, a2, dosage));
    assert(rsid == "rs240");

    reader.seekVariant(120);
    Eigen::VectorXf first_read;
    assert(reader.readVariant(chrom, rsid, pos, a1, a2, first_read));
    reader.seekVariant(120);
    Eigen::VectorXf second_read;
    assert(reader.readVariant(chrom, rsid, pos, a1, a2, second_read));
    assert(first_read.size() == second_read.size());
    for (int i = 0; i < first_read.size(); ++i) {
        if (std::isnan(first_read[i]) || std::isnan(second_read[i])) {
            assert(std::isnan(first_read[i]) && std::isnan(second_read[i]));
        } else {
            assert(std::abs(first_read[i] - second_read[i]) < 1e-6f);
        }
    }
    std::cout << "PASS\n";
}

static void test_layout1_rejected() {
    std::cout << "  test_layout1_rejected ... ";
    const std::string path = "/tmp/cosmic_core_layout1_reject.bgen";
    {
        std::ofstream out(path, std::ios::binary);
        uint32_t offset = 20;
        uint32_t header_length = 20;
        uint32_t n_variants = 0;
        uint32_t n_samples = 0;
        uint32_t flags = 1u << 2;
        out.write(reinterpret_cast<const char*>(&offset), 4);
        out.write(reinterpret_cast<const char*>(&header_length), 4);
        out.write(reinterpret_cast<const char*>(&n_variants), 4);
        out.write(reinterpret_cast<const char*>(&n_samples), 4);
        out.write("bgen", 4);
        out.write(reinterpret_cast<const char*>(&flags), 4);
    }
    cosmic::BgenReader reader;
    reader.open(path);
    bool rejected = false;
    try {
        reader.initialize();
    } catch (const std::runtime_error& exc) {
        rejected = std::string(exc.what()).find("Only BGEN Layout 2 is supported") != std::string::npos;
    }
    assert(rejected);
    std::cout << "PASS\n";
}

int main() {
    std::cout << "BGEN Layout-2 reader tests:\n";
    test_layout2_metadata_and_seek();
    test_layout1_rejected();
    std::cout << "BGEN Layout-2 reader tests PASSED.\n";
    return 0;
}
