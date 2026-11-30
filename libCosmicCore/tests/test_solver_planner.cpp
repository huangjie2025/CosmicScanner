#include "solver_planner.h"

#include <cassert>
#include <iostream>
#include <limits>

using cosmic::PlannerMatrixKind;
using cosmic::PlannerSolverKind;
using cosmic::PlannerSparsity;
using cosmic::SolverRequest;
using cosmic::EstimateQuality;
using cosmic::MemoryBudgetSource;

namespace {

std::size_t gib(std::size_t value) {
    return value * 1024ULL * 1024ULL * 1024ULL;
}

void test_small_dense_problem() {
    SolverRequest request;
    request.model_type = "unit-small-dense";
    request.n_samples = 100;
    request.n_markers = 1000;
    request.system_dimension = 120;
    request.matrix_type = PlannerMatrixKind::Dense;
    request.matrix_sparsity = PlannerSparsity::Dense;
    request.requested_solver = PlannerSolverKind::Auto;
    request.memory_budget = cosmic::make_memory_budget(gib(4), MemoryBudgetSource::UserSpecified);

    auto plan = cosmic::plan_solver(request);
    assert(plan.recommended_solver == PlannerSolverKind::DenseDirect);
    assert(plan.estimate_available);
    assert(plan.estimate_quality == EstimateQuality::Known);
    assert(plan.estimated_memory_bytes > 0);
    assert(plan.memory_budget_available);
    assert(plan.memory_budget_source == MemoryBudgetSource::UserSpecified);
    assert(plan.diagnostic_only);
}

void test_memory_budget_parser() {
    auto sixty_four = cosmic::parse_memory_gib("64");
    assert(sixty_four.ok);
    assert(sixty_four.budget.specified);
    assert(sixty_four.budget.bytes == gib(64));
    assert(sixty_four.budget.source == MemoryBudgetSource::UserSpecified);

    auto half = cosmic::parse_memory_gib("0.5");
    assert(half.ok);
    assert(half.budget.bytes == 512ULL * 1024ULL * 1024ULL);

    assert(!cosmic::parse_memory_gib("not-a-number").ok);
    assert(!cosmic::parse_memory_gib("-1").ok);
    assert(!cosmic::parse_memory_gib("0").ok);
    assert(!cosmic::parse_memory_gib("18446744073709551616").ok);
}

void test_dense_exceeds_memory() {
    SolverRequest request;
    request.model_type = "unit-large-operator";
    request.n_samples = 100000;
    request.n_markers = 500000;
    request.system_dimension = 100000;
    request.matrix_type = PlannerMatrixKind::MatrixFreeOperator;
    request.matrix_sparsity = PlannerSparsity::Sparse;
    request.requested_solver = PlannerSolverKind::Auto;
    request.memory_budget = cosmic::make_memory_budget(gib(1), MemoryBudgetSource::UserSpecified);
    request.matrix_free_operator_available = true;
    request.genotype_operator_available = true;

    auto plan = cosmic::plan_solver(request);
    assert(plan.recommended_solver != PlannerSolverKind::DenseDirect);
    assert(plan.estimate_available);
    assert(plan.estimated_memory_bytes <= request.memory_budget.bytes);
}

void test_explicit_solver_request() {
    SolverRequest request;
    request.model_type = "unit-explicit-pcg";
    request.system_dimension = 10000;
    request.requested_solver = PlannerSolverKind::PCG;
    request.requested_solver_label = "pcg";
    request.sparse_matrix_available = true;
    request.sparse_nonzeros = 50000;
    request.memory_budget = cosmic::make_memory_budget(gib(2), MemoryBudgetSource::UserSpecified);

    auto plan = cosmic::plan_solver(request);
    assert(plan.recommended_solver == PlannerSolverKind::PCG);
    assert(plan.recommendation_reason.find("Explicit solver request") != std::string::npos);
}

void test_unknown_memory_budget() {
    SolverRequest request;
    request.model_type = "unit-unknown-budget";
    request.system_dimension = 1000;
    request.requested_solver = PlannerSolverKind::Auto;
    request.memory_budget_available = false;

    auto plan = cosmic::plan_solver(request);
    assert(plan.estimate_available);
    assert(plan.estimated_memory_bytes > 0);
    assert(plan.memory_budget_available == false);
    assert(plan.memory_budget_source == MemoryBudgetSource::Unknown);
    assert(plan.recommendation_reason.find("Memory budget is unknown") != std::string::npos);
    assert(cosmic::format_solver_plan(plan).find("Memory budget        : unknown") != std::string::npos);
    assert(cosmic::format_solver_plan(plan).find("Memory budget source : UNKNOWN") != std::string::npos);
    assert(cosmic::format_solver_plan(plan).find("Memory budget        : 0") == std::string::npos);
}

void test_overflow_safety() {
    SolverRequest request;
    request.model_type = "unit-overflow";
    request.system_dimension = std::numeric_limits<std::size_t>::max() / 2;
    request.requested_solver = PlannerSolverKind::Auto;
    request.memory_budget = cosmic::make_memory_budget(gib(8), MemoryBudgetSource::UserSpecified);
    request.matrix_free_operator_available = true;

    auto plan = cosmic::plan_solver(request);
    bool saw_overflow = false;
    for (const auto& candidate : plan.candidates) {
        if (candidate.solver == PlannerSolverKind::DenseDirect) {
            saw_overflow = candidate.overflow;
        }
    }
    assert(saw_overflow);
    assert(plan.recommended_solver != PlannerSolverKind::DenseDirect);
}

void test_diagnostic_only_invariant() {
    SolverRequest request;
    request.model_type = "unit-diagnostic-only";
    request.system_dimension = 100000;
    request.requested_solver = PlannerSolverKind::Auto;
    request.current_solver_label = "existing-sparse-ldlt";
    request.memory_budget = cosmic::make_memory_budget(gib(1), MemoryBudgetSource::UserSpecified);
    request.matrix_free_operator_available = true;
    request.diagnostic_only = true;

    auto plan = cosmic::plan_solver(request);
    assert(plan.diagnostic_only);
    assert(plan.current_solver_label == "existing-sparse-ldlt");
}

void test_deterministic_planning() {
    SolverRequest request;
    request.model_type = "unit-deterministic";
    request.n_samples = 2000;
    request.n_markers = 5000;
    request.system_dimension = 2000;
    request.requested_solver = PlannerSolverKind::Auto;
    request.memory_budget = cosmic::make_memory_budget(gib(16), MemoryBudgetSource::UserSpecified);
    request.sparse_matrix_available = true;
    request.sparse_nonzeros = 10000;

    auto first = cosmic::plan_solver(request);
    auto second = cosmic::plan_solver(request);
    assert(first.recommended_solver == second.recommended_solver);
    assert(first.estimated_memory_bytes == second.estimated_memory_bytes);
    assert(first.recommendation_reason == second.recommendation_reason);
    assert(cosmic::format_solver_plan(first) == cosmic::format_solver_plan(second));
}

} // namespace

int main() {
    test_small_dense_problem();
    test_memory_budget_parser();
    test_dense_exceeds_memory();
    test_explicit_solver_request();
    test_unknown_memory_budget();
    test_overflow_safety();
    test_diagnostic_only_invariant();
    test_deterministic_planning();
    std::cout << "SolverPlanner tests passed\n";
    return 0;
}
