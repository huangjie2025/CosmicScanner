#include "models/covariance_gls.h"
#include "design.h"
#include "grm_builder.h"
#include "input/input_common.h"
#include "plink_reader.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace cosmic {
namespace {

using Key = std::pair<std::string, std::string>;
using Fields = std::vector<std::string>;
struct SampleTable {
    Fields names;
    std::map<Key, Fields> rows;
};

Fields fields(const std::string& line) {
    std::istringstream input(line);
    Fields row;
    for (std::string token; input >> token;) row.push_back(token);
    return row;
}

double finiteNumber(const std::string& token, const std::string& context) {
    double value;
    if (!parseDouble(token, value) || !std::isfinite(value))
        throw std::runtime_error(context + ": invalid numeric value " + token);
    return value;
}

SampleTable readTable(const std::string& path, const std::string& namePrefix) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open " + path);
    SampleTable table;
    for (std::string line; std::getline(in, line);) {
        auto row = fields(line);
        if (row.empty()) continue;
        if (row.size() < 3) throw std::runtime_error(path + ": expected FID IID and data");
        if (table.names.empty()) {
            if ((row[0] == "FID" || row[0] == "fid") && (row[1] == "IID" || row[1] == "iid")) {
                table.names.assign(row.begin() + 2, row.end());
                continue;
            }
            for (size_t i = 2; i < row.size(); ++i)
                table.names.push_back(namePrefix + std::to_string(i - 1));
        }
        Key key{row[0], row[1]};
        if (row.size() != table.names.size() + 2)
            throw std::runtime_error(path + ": wrong column count for " + key.second);
        if (!table.rows.emplace(key, Fields(row.begin() + 2, row.end())).second)
            throw std::runtime_error(path + ": duplicate FID/IID " + key.first + "/" + key.second);
    }
    if (table.rows.empty()) throw std::runtime_error(path + ": empty sample table");
    return table;
}

const Fields& sample(const SampleTable& table, const Key& key, const std::string& context) {
    const auto row = table.rows.find(key);
    if (row == table.rows.end())
        throw std::runtime_error(context + ": missing FID/IID " + key.first + "/" + key.second);
    return row->second;
}

struct Measurement {
    Eigen::MatrixXd E;
    size_t input_size;
    double pev_min;
    double pev_max;
};

Measurement loadMeasurement(const std::string& matrix_path, const std::string& id_path,
                            const Fields& fitted_iids, double prior, bool before) {
    std::ifstream ids(id_path), matrix(matrix_path);
    if (!ids || !matrix) throw std::runtime_error("Cannot open PEV matrix or IID file");
    std::map<std::string, Eigen::Index> index;
    for (std::string line; std::getline(ids, line);) {
        const auto row = fields(line);
        if (row.empty()) continue;
        if (row.size() != 1 || !index.emplace(row.front(), index.size()).second)
            throw std::runtime_error("PEV IID file must contain one unique IID per line");
    }
    const Eigen::Index size = index.size();
    if (size == 0) throw std::runtime_error("Empty PEV IID file");
    std::vector<Eigen::Index> selected;
    for (const auto& id : fitted_iids) {
        auto it = index.find(id);
        if (it == index.end()) throw std::runtime_error("PEV matrix missing IID " + id);
        selected.push_back(it->second);
    }
    Eigen::MatrixXd C(size, size);
    for (Eigen::Index i = 0; i < size; ++i) {
        std::string line;
        if (!std::getline(matrix, line)) throw std::runtime_error("PEV matrix has too few rows");
        const auto row = fields(line);
        if (static_cast<Eigen::Index>(row.size()) != size)
            throw std::runtime_error("PEV matrix row width does not match IID count");
        for (Eigen::Index j = 0; j < size; ++j) C(i, j) = finiteNumber(row[j], "PEV matrix");
    }
    for (std::string line; std::getline(matrix, line);)
        if (!fields(line).empty()) throw std::runtime_error("PEV matrix has too many rows");
    if ((C - C.transpose()).cwiseAbs().maxCoeff() > 1e-10 * C.cwiseAbs().maxCoeff())
        throw std::runtime_error("PEV matrix is asymmetric");
    C = ((C + C.transpose()) * 0.5).eval();
    // Validate the supplied full C and the prior before taking a principal submatrix.
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(C, before ? Eigen::EigenvaluesOnly : Eigen::ComputeEigenvectors);
    const auto valid = [prior](const auto& solver) {
        return solver.info() == Eigen::Success && solver.eigenvalues().minCoeff() >= -1e-12 * prior &&
               solver.eigenvalues().maxCoeff() < (1.0 - 1e-12) * prior;
    };
    if (!valid(eig)) throw std::runtime_error("PEV must satisfy 0 <= C < prior * I");
    const double minimum = eig.eigenvalues().minCoeff(), maximum = eig.eigenvalues().maxCoeff();
    if (before) {
        C = C(selected, selected).eval();
        eig.compute(C);
        if (!valid(eig)) throw std::runtime_error("Invalid fitted PEV principal submatrix");
    }
    // On each eigenmode c, sigma*(1/(1-c/sigma)-1) = c/(1-c/sigma).
    // Form the measurement covariance without forming a matrix inverse.
    const Eigen::ArrayXd c = eig.eigenvalues().array().max(0.0);
    const Eigen::VectorXd noise = c / (1.0 - c / prior);
    Eigen::MatrixXd E = eig.eigenvectors() * noise.asDiagonal() * eig.eigenvectors().transpose();
    if (!before) E = E(selected, selected).eval();
    if (!E.allFinite()) throw std::runtime_error("Non-finite measurement covariance");
    return {std::move(E), static_cast<size_t>(size), minimum, maximum};
}

void help() {
    std::cout << "cosmicscanner --covariance-gls --bfile PREFIX --pheno FILE "
                 "--pev-matrix FILE --pev-iids FILE\n"
                 "  --prior-variance SIGMA --pev-subset-order before|after "
                 "--reml-vg VA --reml-ve NUGGET --out PREFIX\n"
                 "  [--covar FILE] [--qcovar FILE] [--threads N]\n"
                 "Fixed SNP GLS with supplied null V = E + VA*G + NUGGET*I.\n"
                 "VA and NUGGET are fixed nonnegative second-stage variances.\n"
                 "PEV is dense whitespace numeric; IID file has one IID per row, no header.\n"
                 "before: subset C then deregress; after: deregress full C then subset E.\n"
                 "FID IID phenotype/covariate tables may have a header; every FAM row is required.\n";
}

}  // namespace

int runCovarianceGls(int argc, char* argv[]) {
    const std::set<std::string> supported{
        "--bfile", "--pheno", "--pev-matrix", "--pev-iids", "--prior-variance", "--pev-subset-order",
        "--reml-vg", "--reml-ve", "--out", "--covar", "--qcovar", "--threads"};
    std::map<std::string, std::string> args;
    for (int k = 2; k < argc; ++k) {
        const std::string option = argv[k];
        if (option == "--help" && argc == 3) {
            help();
            return 0;
        }
        if (!supported.count(option) || k + 1 >= argc || std::string(argv[k + 1]).rfind("--", 0) == 0)
            throw std::runtime_error("Invalid covariance GLS option " + option + "; use --covariance-gls --help");
        if (!args.emplace(option, argv[++k]).second)
            throw std::runtime_error("Duplicate covariance GLS option " + option);
    }
    for (const auto& option : {"--bfile", "--pheno", "--pev-matrix", "--pev-iids", "--prior-variance",
                               "--pev-subset-order", "--reml-vg", "--reml-ve", "--out"})
        if (!args.count(option)) throw std::runtime_error(std::string("Covariance GLS requires ") + option);

    const double va = finiteNumber(args.at("--reml-vg"), "--reml-vg");
    const double nugget = finiteNumber(args.at("--reml-ve"), "--reml-ve");
    const double prior = finiteNumber(args.at("--prior-variance"), "--prior-variance");
    if (prior <= 0 || va < 0 || nugget < 0) throw std::runtime_error("Invalid variance component value");
    const auto& order = args.at("--pev-subset-order");
    if (order != "before" && order != "after") throw std::runtime_error("Expected before or after for --pev-subset-order");
    const double threads = args.count("--threads") ? finiteNumber(args.at("--threads"), "--threads") : 1;
    if (threads < 1 || threads > 1024 || threads != std::floor(threads))
        throw std::runtime_error("--threads requires an integer between 1 and 1024");

    Eigen::setNbThreads(static_cast<int>(threads));
    const auto start = std::chrono::steady_clock::now();
    PlinkReader plink;
    plink.load(args.at("--bfile"));
    const auto phenotypes = readTable(args.at("--pheno"), "trait");
    if (phenotypes.names.size() != 1) throw std::runtime_error("Expected a single phenotype column");
    const auto categories = args.count("--covar") ? readTable(args.at("--covar"), "factor") : SampleTable{};
    const auto quantities = args.count("--qcovar") ? readTable(args.at("--qcovar"), "cov") : SampleTable{};
    Fields iids;
    std::set<std::string> seen;
    std::vector<GenRecord> records;
    const Eigen::Index n = plink.getNumSamples();
    Eigen::VectorXd y(n);
    for (const auto& entry : plink.getFamInfo()) {
        const Key key{entry.fid, entry.iid};
        if (!seen.insert(entry.iid).second) throw std::runtime_error("Duplicate PLINK IID " + entry.iid);
        const auto& token = sample(phenotypes, key, "Phenotype").front();
        if (isMissing(token)) throw std::runtime_error("Missing phenotype for IID " + entry.iid);
        y(iids.size()) = finiteNumber(token, "Phenotype for IID " + entry.iid);
        GenRecord record{};
        if (!categories.names.empty()) {
            record.cats = sample(categories, key, "Categorical covariates");
            for (const auto& cat : record.cats)
                if (isMissing(cat)) throw std::runtime_error("Missing categorical covariate for IID " + entry.iid);
        }
        if (!quantities.names.empty()) {
            for (const auto& val : sample(quantities, key, "Quantitative covariates")) {
                if (isMissing(val)) throw std::runtime_error("Missing quantitative covariate for IID " + entry.iid);
                record.nums.push_back(finiteNumber(val, "Quantitative covariate for IID " + entry.iid));
            }
        }
        iids.push_back(entry.iid);
        records.push_back(std::move(record));
    }

    const auto design = buildFixedDesignGeneric(records, false, categories.names, quantities.names);
    if (n <= design.p + 1 || std::set<std::string>(design.names.begin(), design.names.end()).size() != design.names.size())
        throw std::runtime_error("Invalid fixed-effect dimension or duplicate design columns");
    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(n, design.p);
    for (Eigen::Index i = 0; i < n; ++i)
        for (const auto& term : design.rows[i]) X(i, term.first) = term.second;

    auto measurement = loadMeasurement(args.at("--pev-matrix"), args.at("--pev-iids"), iids,
                                       prior, order == "before");
    auto& V = measurement.E;
    V.diagonal().array() += nugget;
    if (va > 0) {
        GrmBuilder::Options options;
        options.thread_num = static_cast<int>(threads);
        options.min_maf = 0;
        GrmBuilder grm(options);
        grm.compute(plink);
        if (!std::isfinite(grm.getSum2pq()) || grm.getSum2pq() <= 0)
            throw std::runtime_error("No polymorphic markers for the additive GRM");
        V.noalias() += (0.95 * va) * grm.getGrm();
        V.diagonal().array() += 0.05 * va;
    }
    if (!V.allFinite()) throw std::runtime_error("Non-finite marginal covariance");
    const auto factor_start = std::chrono::steady_clock::now();
    Eigen::LLT<Eigen::MatrixXd> chol(V);
    const auto cholesky_done = std::chrono::steady_clock::now();
    if (chol.info() != Eigen::Success)
        throw std::runtime_error("Marginal covariance is not positive definite");
    const double rcond = chol.rcond();
    if (!std::isfinite(rcond) || rcond < 1e-12)
        throw std::runtime_error("Marginal covariance is non-positive-definite or ill-conditioned");

    X = chol.matrixL().solve(X).eval();
    y = chol.matrixL().solve(y).eval();
    const Eigen::RowVectorXd scale = X.colwise().stableNorm();
    if ((scale.array() <= 0).any() || !scale.allFinite())
        throw std::runtime_error("Invalid whitened fixed-effect column scale");
    X.array().rowwise() /= scale.array();
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(X);
    if (qr.rank() != design.p || !y.allFinite()) throw std::runtime_error("Rank-deficient design or non-finite phenotype");
    const Eigen::MatrixXd Q = qr.householderQ() * Eigen::MatrixXd::Identity(n, design.p);
    const Eigen::VectorXd yr = y - Q * (Q.transpose() * y);
    const Eigen::VectorXd beta_null = qr.solve(y).cwiseQuotient(scale.transpose());
    if (!beta_null.allFinite()) throw std::runtime_error("Non-finite null fixed-effect estimate");

    const auto factor_done = std::chrono::steady_clock::now();
    std::ofstream assoc(args.at("--out") + ".assoc.txt"), meta(args.at("--out") + ".covariance_gls.meta.tsv");
    if (!assoc || !meta) throw std::runtime_error("Cannot open covariance GLS output files");
    assoc << std::setprecision(15) << "CHR\tSNP\tBP\tA1\tA2\tFREQ\tN\tN_OBS\tBETA\tSE\tZ\tP\tSTATUS\n";
    constexpr size_t block_size = 256;
    size_t tested = 0, imputed = 0;
    for (size_t first = 0; first < plink.getNumSnps(); first += block_size) {
        const size_t width = std::min(block_size, plink.getNumSnps() - first);
        Eigen::MatrixXd block(n, width);
        Fields status(width, "OK");
        std::vector<double> freq(width);
        std::vector<int> observed(width);
        for (size_t j = 0; j < width; ++j) {
            Eigen::VectorXd dosage;
            plink.readSnp(first + j, dosage);
            double sum = 0;
            for (Eigen::Index i = 0; i < n; ++i)
                if (std::isfinite(dosage(i))) { sum += dosage(i); ++observed[j]; }
            const int count = observed[j];
            if (!count) status[j] = "ALL_MISSING";
            const double mean = count ? sum / count : 0;
            freq[j] = mean / 2;
            imputed += n - count;
            for (Eigen::Index i = 0; i < n; ++i)
                block(i,j) = std::isfinite(dosage(i)) ? dosage(i) - mean : 0;
            if (count && block.col(j).squaredNorm() == 0) status[j] = "MONOMORPHIC";
        }
        chol.matrixL().solveInPlace(block);
        const Eigen::RowVectorXd norm2 = block.colwise().squaredNorm();
        block -= (Q * (Q.transpose() * block)).eval();
        for (size_t j = 0; j < width; ++j) {
            const auto& marker = plink.getBimInfo()[first + j];
            const double information = block.col(j).squaredNorm();
            if (!std::isfinite(information)) throw std::runtime_error("Non-finite SNP information for " + marker.id);
            if (status[j] == "OK" && information <= 1e-24 * norm2(j))
                status[j] = "ALIASED";
            assoc << marker.chrom << '\t' << marker.id << '\t' << marker.bp_pos << '\t'
                  << marker.alt << '\t' << marker.ref << '\t';
            if (observed[j]) assoc << freq[j]; else assoc << "NA";
            assoc << '\t' << n << '\t' << observed[j] << '\t';
            if (status[j] == "OK") {
                const double se = 1 / std::sqrt(information);
                const double beta = block.col(j).dot(yr) / information;
                const double z = beta / se;
                if (!std::isfinite(z) || !std::isfinite(beta) || !std::isfinite(se))
                    throw std::runtime_error("Non-finite association estimate for " + marker.id);
                assoc << beta << '\t' << se << '\t' << z << '\t' << std::erfc(std::abs(z) / std::sqrt(2.0));
                ++tested;
            } else {
                assoc << "NA\tNA\tNA\tNA";
            }
            assoc << '\t' << status[j] << '\n';
        }
    }
    if (!tested) throw std::runtime_error("No estimable SNPs in covariance GLS");
    const auto done = std::chrono::steady_clock::now();
    meta << std::setprecision(17) << "MODEL\tFIXED_SNP_COVARIANCE_GLS\n"
         << "VARIANCE_MODE\tSUPPLIED_NULL_COMPONENTS\nVA\t" << va << "\nNUGGET\t" << nugget
         << "\nSERVICE_SIRE_PRIOR\t" << prior << "\nPEV_SUBSET_ORDER\t" << order
         << "\nPEV_ROWS\t" << measurement.input_size << "\nPEV_MIN_EIG\t" << measurement.pev_min
         << "\nPEV_MAX_EIG\t" << measurement.pev_max << "\nV_RCOND\t" << rcond
         << "\nV_CHOLESKY_SECONDS\t" << std::chrono::duration<double>(cholesky_done - factor_start).count()
         << "\nN_MATCHED\t" << n << "\nN_PHENOTYPE_ROWS\t" << phenotypes.rows.size()
         << "\nN_CATEGORICAL_ROWS\t" << categories.rows.size() << "\nN_QUANTITATIVE_ROWS\t" << quantities.rows.size()
         << "\nP_FIXED\t" << design.p << "\nN_TESTED\t" << tested
         << "\nN_IMPUTED_GENOTYPES\t" << imputed
         << "\nCOVARIANCE_SET_UP_SECONDS\t" << std::chrono::duration<double>(factor_done - start).count()
         << "\nSCAN_SECONDS\t" << std::chrono::duration<double>(done - factor_done).count() << '\n';
    for (Eigen::Index j = 0; j < design.p; ++j)
        meta << "FIXED_BETA_" << design.names[j] << '\t' << beta_null(j) << '\n';
    for (size_t j = 0; j < categories.names.size(); ++j) {
        auto ref = std::min_element(records.begin(), records.end(), [j](const auto& a, const auto& b) {
            return a.cats[j] < b.cats[j];
        });
        meta << "REFERENCE_" << categories.names[j] << '\t' << ref->cats[j] << '\n';
    }
    assoc.close();
    meta.close();
    if (!assoc || !meta) throw std::runtime_error("Failed to write covariance GLS output");
    std::cout << "Covariance GLS: " << n << " matched samples, " << tested << " SNPs tested\n";
    return 0;
}

}  // namespace cosmic
