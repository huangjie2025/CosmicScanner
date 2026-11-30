#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace cosmic {

// Relationship indices refer to the complete supplied animal universe.
template<class Factorize>
double repeatabilityFullRecordLogLikelihood(
    const Eigen::MatrixXd& relationship, const std::vector<int>& additive,
    const std::vector<int>& pe, const Eigen::MatrixXd& x, const Eigen::VectorXd& y,
    const Eigen::VectorXd& weights, double vg, double vpe, double ve,
    Eigen::MatrixXd& V_exact, const Factorize& factorize) {
    if (!(vg >= 0.0) || !(vpe >= 0.0) || !(ve > 0.0)) return -std::numeric_limits<double>::infinity();
    const int n = y.size();
    const int p = x.cols();
    V_exact.resize(n, n);
    for (int i = 0; i < n; ++i) {
        int si = additive[i];
        for (int j = 0; j <= i; ++j) {
            int sj = additive[j];
            double value = vg * relationship(si, sj);
            if (pe[i] == pe[j]) value += vpe;
            if (i == j) {
                double wi = (weights.size() == n) ? weights[i] : 1.0;
                value += ve / wi;
            }
            V_exact(i, j) = value;
            V_exact(j, i) = value;
        }
    }

    Eigen::LDLT<Eigen::MatrixXd> v_solver;
    if (!factorize(V_exact, v_solver)) return -std::numeric_limits<double>::infinity();
    Eigen::VectorXd Dv = v_solver.vectorD();
    if ((Dv.array() <= 0.0).any()) return -std::numeric_limits<double>::infinity();
    double log_det_v = Dv.array().log().sum();

    Eigen::MatrixXd VinvX = v_solver.solve(x);
    Eigen::VectorXd Vinvy = v_solver.solve(y);
    Eigen::MatrixXd XtVinvX = x.transpose() * VinvX;
    Eigen::LDLT<Eigen::MatrixXd> x_solver;
    if (!factorize(XtVinvX, x_solver)) return -std::numeric_limits<double>::infinity();
    Eigen::VectorXd Dx = x_solver.vectorD();
    if ((Dx.array() <= 0.0).any()) return -std::numeric_limits<double>::infinity();
    double log_det_xt = Dx.array().log().sum();
    Eigen::VectorXd beta = x_solver.solve(x.transpose() * Vinvy);
    Eigen::VectorXd Py = Vinvy - VinvX * beta;
    double yPy = y.dot(Py);
    double logL = -0.5 * (log_det_v + log_det_xt + yPy + (n - p) * std::log(2.0 * M_PI));
    return std::isfinite(logL) ? logL : -std::numeric_limits<double>::infinity();
}

struct RepeatabilityVceRefinement {
    double vg, vpe, ve, log_likelihood;
    int iterations = 0;
    bool converged = false;
};

// Existing full-record Repeatability REML refinement. The caller supplies
// the record likelihood under its additive relationship (G or H).
template<class Likelihood>
RepeatabilityVceRefinement refineRepeatabilityFullRecordVce(
    double vg, double vpe, double ve, double total_var_obs, int iteration_limit,
    const Likelihood& exact_repeatability_logL) {
    const double min_var = std::max(total_var_obs * 1e-10, 1e-10);
    const double base_logL = exact_repeatability_logL(vg, vpe, ve);
    if (!std::isfinite(base_logL)) return {vg, vpe, ve, base_logL};
    struct StartPoint { double vg, vpe, ve; };
    std::vector<StartPoint> starts = {
        {std::max(vg, min_var), std::max(vpe, min_var), std::max(ve, min_var)},
        {std::max(1.0, min_var), std::max(1.0, min_var), std::max(8.0, min_var)},
        {std::max(0.5, min_var), std::max(0.5, min_var), std::max(10.0, min_var)},
        {std::max(2.0, min_var), std::max(2.0, min_var), std::max(6.0, min_var)},
        {std::max(0.1, min_var), std::max(3.0, min_var), std::max(8.0, min_var)},
        {std::max(total_var_obs * 0.10, min_var), std::max(total_var_obs * 0.10, min_var), std::max(total_var_obs * 0.80, min_var)},
        {std::max(total_var_obs * 0.05, min_var), std::max(total_var_obs * 0.20, min_var), std::max(total_var_obs * 0.75, min_var)},
        {std::max(total_var_obs * 0.20, min_var), std::max(total_var_obs * 0.05, min_var), std::max(total_var_obs * 0.75, min_var)},
        {std::max(total_var_obs * 0.15, min_var), std::max(total_var_obs * 0.25, min_var), std::max(total_var_obs * 0.60, min_var)},
    };

    RepeatabilityVceRefinement result{vg, vpe, ve, base_logL};
    double global_best = base_logL;
    double best_lv[3] = {std::log(std::max(vg, min_var)), std::log(std::max(vpe, min_var)), std::log(std::max(ve, min_var))};
    for (const auto& start : starts) {
        double lv[3] = {std::log(start.vg), std::log(start.vpe), std::log(start.ve)};
        double current = exact_repeatability_logL(std::exp(lv[0]), std::exp(lv[1]), std::exp(lv[2]));
        if (!std::isfinite(current)) continue;

        double step = 1.0;
        int max_iter = std::max(1, iteration_limit);
        int iter = 0;
        for (; iter < max_iter && step > 5e-5; ++iter) {
            bool improved = false;
            for (int d = 0; d < 3; ++d) {
                for (double dir : {-1.0, 1.0}) {
                    double cand[3] = {lv[0], lv[1], lv[2]};
                    cand[d] += dir * step;
                    double cvg = std::max(std::exp(cand[0]), min_var);
                    double cvpe = std::max(std::exp(cand[1]), min_var);
                    double cve = std::max(std::exp(cand[2]), min_var);
                    double logL = exact_repeatability_logL(cvg, cvpe, cve);
                    if (std::isfinite(logL) && logL > current + 1e-8) {
                        lv[0] = std::log(cvg); lv[1] = std::log(cvpe); lv[2] = std::log(cve);
                        current = logL;
                        improved = true;
                    }
                }
            }
            if (!improved) step *= 0.5;
        }

        if (current > global_best || (current == global_best && !result.converged)) {
            global_best = current;
            result.iterations = iter;
            result.converged = step <= 5e-5;
            best_lv[0] = lv[0]; best_lv[1] = lv[1]; best_lv[2] = lv[2];
        }
    }

    if (global_best > base_logL) {
        result.vg = std::exp(best_lv[0]);
        result.vpe = std::exp(best_lv[1]);
        result.ve = std::exp(best_lv[2]);
        result.log_likelihood = global_best;
    }
    return result;
}

} // namespace cosmic
