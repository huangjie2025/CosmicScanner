#include "models/repeatability_ss_cli.h"
#include "models/repeatability_ss_association_input.h"
#include "run_manifest.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <omp.h>

namespace cosmic {
namespace {

std::vector<std::string> columns(const std::string& value) {
    if (value.empty()) return {};
    std::vector<std::string> out;
    std::istringstream stream(value);
    for (std::string token; std::getline(stream,token,',');) {
        if (token.empty()) throw std::invalid_argument("Empty entry in option: "+value);
        out.push_back(token);
    }
    if (value.back()==',') throw std::invalid_argument("Empty entry in option: "+value);
    return out;
}

std::ofstream output(const std::string& path) {
    std::ofstream file(path);
    if (!file) throw std::runtime_error("Cannot write "+path);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << std::setprecision(17);
    return file;
}

void writePlot(const std::string& path, const RepeatabilitySsAssociationResult& result, bool qq) {
    const bool fixed = result.mode == RepeatabilitySsVcMode::FixedReference;
    std::vector<const RepeatabilitySsAssociationRow*> rows;
    for (const auto& row : result.markers)
        if (row.statistics && row.statistics->p > 0) rows.push_back(&row);
    std::sort(rows.begin(),rows.end(),[qq](const auto* a,const auto* b) {
        if (qq) return a->statistics->p < b->statistics->p;
        return std::tie(a->chromosome,a->position) < std::tie(b->chromosome,b->position);
    });
    std::map<std::string,double> end, offset;
    for (const auto* row : rows) end[row->chromosome] = std::max(end[row->chromosome],double(row->position));
    double genome = 0;
    for (const auto& [chr,bp] : end) { offset[chr] = genome; genome += bp+1; }
    double ymax = 1;
    for (const auto* row : rows) ymax = std::max(ymax,-std::log10(row->statistics->p));
    if (qq && !rows.empty()) ymax = std::max(ymax,std::log10(2.*rows.size()));
    auto svg = output(path);
    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 800 440\">\n"
        << "<rect width=\"800\" height=\"440\" fill=\"white\"/>\n"
        << "<text x=\"55\" y=\"27\" font-size=\"18\">" << (qq?"QQ":"Manhattan")
        << (fixed?" — fixed-VC conditional P":" — experimental P_DIAGNOSTIC") << "</text>\n"
        << "<path d=\"M55 47 V390 H765\" stroke=\"black\" fill=\"none\"/>\n"
        << "<text x=\"310\" y=\"425\">" << (qq?"Expected -log10(P)":"Cumulative genome position")
        << "</text><text transform=\"translate(20 310) rotate(-90)\">Observed -log10(P)</text>\n";
    const auto label = [&](double x, double y, const std::string& value) {
        svg << "<text x=\"" << x << "\" y=\"" << y
            << "\" font-size=\"11\" text-anchor=\"middle\">";
        for (char c : value) {
            if (c=='&') svg << "&amp;";
            else if (c=='<') svg << "&lt;";
            else if (c=='>') svg << "&gt;";
            else svg << c;
        }
        svg << "</text>\n";
    };
    for (int tick=0;tick<=4;++tick) {
        std::ostringstream text;
        text << std::setprecision(3) << ymax*tick/4;
        label(42,394-343.*tick/4,text.str());
        if (qq) label(55+710.*tick/4,405,text.str());
    }
    if (!qq)
        for (const auto& [chr,bp] : end)
            label(55+710*(offset.at(chr)+bp/2)/genome,405,chr);
    if (qq) svg << "<path d=\"M55 390 L765 47\" stroke=\"#999\"/>\n";
    if (rows.empty()) svg << "<text x=\"260\" y=\"215\">No eligible tail probabilities</text>\n";
    for (std::size_t i=0;i<rows.size();++i) {
        const auto& row = *rows[i];
        const double x = qq ? -std::log10((i+.5)/rows.size())/ymax :
            (offset.at(row.chromosome)+row.position)/genome;
        const double y = -std::log10(row.statistics->p)/ymax;
        svg << "<circle cx=\"" << 55+710*x << "\" cy=\"" << 390-343*y
            << "\" r=\"2\" fill=\"#285987\"/>\n";
    }
    svg << "</svg>\n";
    svg.close();
}

} // namespace

int runRepeatabilitySsCli(const GwasConfig& cfg, const std::vector<std::string>& args) {
    static const std::set<std::string> valued {
        "--model","--bfile","--pheno","--ped","--input-trait","--record-qcovars",
        "--record-ccovars","--time-covariate","--record-weight","--repeatability-ss-vc","--repeatability-ss-scan-cov",
        "--chr","--snp-block-size","--out","-o","--threads","--reml-vg","--reml-vpe",
        "--reml-ve","--reml-maxit","--blend-g"
    };
    for (std::size_t i=1;i<args.size();++i) {
        if (args[i]=="--gwas") continue;
        if (!valued.count(args[i]) || i+1==args.size() || args[i+1].rfind("--",0)==0)
            throw std::invalid_argument("Unsupported or incomplete Repeatability ssGWAS option: "+args[i]);
        ++i;
    }
    if (cfg.bfile_prefix.empty() || cfg.pheno_file.empty() || cfg.ped_file.empty() || cfg.input_trait.empty())
        throw std::invalid_argument("Repeatability ssGWAS requires --bfile, --pheno, --pedigree and --input-trait");
    if (cfg.num_threads < 0 || cfg.reml_maxit < 1 || cfg.repeatability_ss_block_size < 1)
        throw std::invalid_argument("Invalid thread count, REML iteration limit or SNP block size");

    RepeatabilitySsAssociationOptions options;
    if (cfg.repeatability_ss_vc=="full-g") options.mode=RepeatabilitySsVcMode::ExperimentalReml;
    else if (cfg.repeatability_ss_vc=="loco") options.mode=RepeatabilitySsVcMode::ExperimentalLocoReml;
    else if (cfg.repeatability_ss_vc!="fixed")
        throw std::invalid_argument("--repeatability-ss-vc requires fixed, full-g or loco");
    if (cfg.repeatability_ss_scan_cov=="full-h") options.scan_covariance=RepeatabilitySsScanCovariance::FullH;
    else if (cfg.repeatability_ss_scan_cov!="loco")
        throw std::invalid_argument("--repeatability-ss-scan-cov requires loco or full-h");
    const bool fixed = options.mode == RepeatabilitySsVcMode::FixedReference;
    const auto initial = [fixed](double value,double fallback) { return !fixed && value==-1 ? fallback : value; };
    options.parameters={initial(cfg.reml_vg,.3),initial(cfg.reml_vpe,.2),initial(cfg.reml_ve,.7),0.,1.,cfg.blend_g};
    if (!(std::isfinite(options.parameters.sigma_a2) && options.parameters.sigma_a2>0 &&
          std::isfinite(options.parameters.sigma_pe2) && options.parameters.sigma_pe2>=0 &&
          std::isfinite(options.parameters.sigma_e2) && options.parameters.sigma_e2>0 &&
          std::isfinite(cfg.blend_g) && cfg.blend_g>=0 && cfg.blend_g<=1))
        throw std::invalid_argument("Invalid variance components or blend; fixed mode requires --reml-vg, --reml-vpe and --reml-ve");
    options.reml.max_iterations=cfg.reml_maxit;
    options.marker_block_size=cfg.repeatability_ss_block_size;
    options.chromosomes=columns(cfg.scan_chr);
    options.retain_failed_nulls=true;
    const RepeatabilitySsPhenotypeColumns phenotype{cfg.input_trait,cfg.repeatability_ss_time,
        cfg.repeatability_ss_weight,columns(cfg.record_qcovars),columns(cfg.record_ccovars)};
    if (cfg.num_threads>0) omp_set_num_threads(cfg.num_threads);

    const auto& prefix = cfg.out_prefix;
    if (prefix.empty()) throw std::invalid_argument("Output prefix must be nonempty");
    for (const char* suffix : {".assoc.txt",".vc.tsv",".loco.tsv",".performance.tsv",".reml-trace.tsv",".log",".qq.svg",".manhattan.svg"})
        if (std::filesystem::exists(prefix+suffix))
            throw std::runtime_error("Output already exists: "+prefix+suffix);
    const auto parent = std::filesystem::path(prefix).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    auto log = output(prefix+".log");
    log << "Repeatability ssGWAS\n";
    for (const auto& arg : cfg.command_argv) log << std::quoted(arg) << ' ';
    log << "\nTRAIT\t" << phenotype.trait << "\nVC_MODE\t" << cfg.repeatability_ss_vc
        << "\nSCAN_COV\t" << cfg.repeatability_ss_scan_cov << "\nTHREADS\t" << omp_get_max_threads() << '\n' << std::flush;
    const auto start = std::chrono::steady_clock::now();

    try {
        auto result = runRepeatabilitySsAssociationFromPlink(
            cfg.bfile_prefix,cfg.pheno_file,cfg.ped_file,0,0,false,options,phenotype);
        auto assoc = output(prefix+".assoc.txt");
        writeRepeatabilitySsAssociationTsv(assoc,result);
        assoc.close();
        auto vc = output(prefix+".vc.tsv");
        auto trace = output(prefix+".reml-trace.tsv");
        trace << "SCOPE\tITERATION\tVC_G\tVC_PE\tVC_E\tLOGLIK\tSCORE_G\tSCORE_PE\tSCORE_E"
                 "\tSTEP_G\tSTEP_PE\tSTEP_E\tACCEPTED_SCALE\n";
        vc << "SCOPE\tVC_MODE\tVC_G\tVC_PE\tVC_E\tREML_STATUS\tREML_ITERATIONS\tLOG_LIKELIHOOD\tACCEPTED\tMESSAGE\tSCORE_G\tSCORE_PE\tSCORE_E\tAI_MIN_EIG\tAI_MID_EIG\tAI_MAX_EIG\tAI_CONDITION\n";
        const auto vc_row = [&](const std::string& scope,const RepeatabilitySsFixedVc& par,
                                const std::optional<RepeatabilitySsRemlResult>& fit) {
            vc << scope << '\t' << cfg.repeatability_ss_vc << '\t';
            if (fit) {
                log << "REML\t" << scope << '\t' << toString(fit->status) << '\t' << fit->message << '\n';
                vc << fit->parameters.sigma_a2 << '\t' << fit->parameters.sigma_pe2 << '\t'
                   << fit->parameters.sigma_e2 << '\t' << toString(fit->status) << '\t' << fit->iterations << '\t';
                if (fit->final_evaluation.py.size()) vc << fit->final_evaluation.restricted_log_likelihood;
                else vc << "NA";
                vc << '\t' << (fit->status==RepeatabilitySsRemlStatus::CONVERGED?"YES":"NO") << '\t' << fit->message;
                const auto& evaluation = fit->final_evaluation;
                if (evaluation.py.size()) {
                    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> ai(evaluation.average_information);
                    for (int i=0;i<3;++i) vc << '\t' << evaluation.score(i);
                    for (int i=0;i<3;++i) vc << '\t' << ai.eigenvalues()(i);
                    vc << '\t' << evaluation.ai_condition_estimate << '\n';
                } else vc << "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
                for (const auto& step : fit->trajectory) {
                    trace << scope << '\t' << step.iteration << '\t' << step.parameters.sigma_a2
                          << '\t' << step.parameters.sigma_pe2 << '\t' << step.parameters.sigma_e2
                          << '\t' << step.restricted_log_likelihood;
                    for (int i=0;i<3;++i) trace << '\t' << step.score(i);
                    for (int i=0;i<3;++i) trace << '\t' << step.proposed_step(i);
                    trace << '\t' << step.accepted_step_scale << '\n';
                }
            } else vc << par.sigma_a2 << '\t' << par.sigma_pe2 << '\t' << par.sigma_e2
                      << "\tNOT_RUN\tNA\tNA\tYES\tSUPPLIED\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n";
        };
        if (options.mode!=RepeatabilitySsVcMode::ExperimentalLocoReml)
            vc_row("GLOBAL",result.parameters,result.null_fit);
        auto loco = output(prefix+".loco.tsv");
        loco << "CHR\tLOCO_STATUS\tBACKGROUND_MARKERS\tS_RAW_LOCO\tCONSTRUCTION_SECONDS\tSCAN_COV\tS_RAW_BACKGROUND\n";
        bool refused=false;
        for (const auto& [chr,summary] : result.chromosomes) {
            log << "LOCO\t" << chr << '\t' << summary.status << '\t' << summary.background_markers << '\n';
            loco << chr << '\t' << summary.status << '\t' << summary.background_markers << '\t';
            if (cfg.repeatability_ss_scan_cov=="loco") loco << summary.s_raw;
            else loco << "NA";
            loco << '\t' << summary.construction_seconds << '\t'
                 << cfg.repeatability_ss_scan_cov << '\t' << summary.s_raw << '\n';
            if (summary.null_fit) vc_row(chr,summary.parameters,summary.null_fit);
            refused |= summary.status!="OK";
        }
        vc.close();
        trace.close();
        loco.close();
        writePlot(prefix+".qq.svg",result,true);
        writePlot(prefix+".manhattan.svg",result,false);
        auto performance = output(prefix+".performance.tsv");
        performance << "WALL_SECONDS\tPEAK_RSS_BYTES\n"
            << std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()
            << '\t' << peak_rss_bytes() << '\n';
        performance.close();
        log << "MARKERS\t" << result.markers.size() << "\nSTATUS\t" << (refused?"REML_REFUSED":"COMPLETE") << '\n';
        log.close();
        std::cout << "Repeatability ssGWAS outputs: " << prefix << ".*\n";
        if (refused) std::cerr << "One or more REML null fits refused; see " << prefix << ".vc.tsv\n";
        return refused ? 1 : 0;
    } catch (const std::exception& e) {
        log << "ERROR\t" << e.what() << '\n';
        throw;
    }
}

} // namespace cosmic
