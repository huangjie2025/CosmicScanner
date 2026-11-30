#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <functional>
#include <memory>
#include <vector>

#include "models/a22_inverse_operator.h"
#include "models/h_inverse_operator.h"
#include "models/pev_operator.h"
#include "models/repeatability_single_step_model.h"
#include "matrix_adapter.h"

namespace cosmic {

struct RepeatabilitySsOperatorOptions {
    double tolerance = 1e-10;
    int max_iterations = 4000;
    int selected_rhs_block_size = 16;
};

struct RepeatabilitySsOperatorDiagnostics {
    int dimension = 0;
    long long a_inverse_nonzeros = 0;
    long long h_inverse_effective_nonzeros = 0;
    long long mme_operator_applications = 0;
    long long selected_rhs_count = 0;
    int solve_iterations = 0;
    double solve_relative_residual = 0.0;
    double solve_seconds = 0.0;
    double selected_seconds = 0.0;
    std::string backend = "operator-pcg";
};

// Exact fixed-VC operator for [fixed, additive, PE].  It never constructs H,
// Za, Zpe, or a dense MME.  G_EFFECT precision remains dense in P1-B; APY is
// deliberately outside this exact path.
class RepeatabilitySsMmeOperator {
public:
    RepeatabilitySsMmeOperator(const RepeatabilitySsIndexMap& index,
                               const RepeatabilitySsDesign& design,
                               const Eigen::SparseMatrix<double>& a_inverse,
                               const Eigen::MatrixXd& g_effect,
                               const RepeatabilitySsFixedVc& parameters,
                               RepeatabilitySsOperatorOptions options = {});

    int dimension() const { return dimension_; }
    int fixedDimension() const { return fixed_dimension_; }
    int animalDimension() const { return animal_dimension_; }
    bool hasPe() const { return has_pe_; }

    Eigen::VectorXd apply_Hinv(const Eigen::VectorXd& x) const;
    Eigen::VectorXd apply_MME(const Eigen::VectorXd& x) const;
    Eigen::VectorXd rhs() const;
    Eigen::VectorXd solve_MME();
    Eigen::MatrixXd solve_selected(const std::vector<int>& coefficient_positions,
                                   bool scale_as_pev = true);
    Eigen::SparseMatrix<double> materialize_sparse_MME(double drop_tolerance = 0.0) const;

    void apply_genotype_block(const Eigen::Ref<const Eigen::MatrixXd>& marker_block,
                              const Eigen::VectorXd& g_effect_solution,
                              double s_raw,
                              Eigen::Ref<Eigen::VectorXd> effects) const;

    // Exact iterative diagonal of B PEV(a_g) B'.  This is streaming in marker
    // memory but costs one MME solve per marker; it is not an approximation.
    Eigen::VectorXd stream_snp_prediction_error_variance(
        const Eigen::MatrixXd& centered_genotype, double s_raw,
        int marker_block_size = 64);

    const RepeatabilitySsOperatorDiagnostics& diagnostics() const { return diagnostics_; }
    const HInverseOperator& hInverseOperator() const { return *h_inverse_; }
    const Eigen::MatrixXd& gEffectInverse() const { return g_effect_inverse_; }

private:
    MatrixFreePEVOperator makeSolver() const;
    Eigen::VectorXd precondition(const Eigen::VectorXd& x) const;

    const RepeatabilitySsIndexMap* index_ = nullptr;
    const RepeatabilitySsDesign* design_ = nullptr;
    RepeatabilitySsFixedVc parameters_;
    RepeatabilitySsOperatorOptions options_;
    int fixed_dimension_ = 0;
    int animal_dimension_ = 0;
    int pe_dimension_ = 0;
    int dimension_ = 0;
    bool has_pe_ = false;
    Eigen::SparseMatrix<double> a_inverse_;
    Eigen::MatrixXd g_effect_inverse_;
    std::unique_ptr<DenseMatrixAdapter> genomic_precision_;
    std::unique_ptr<A22InverseOperator> a22_inverse_;
    std::unique_ptr<HInverseOperator> h_inverse_;
    Eigen::VectorXd preconditioner_diagonal_;
    mutable RepeatabilitySsOperatorDiagnostics diagnostics_;
};

} // namespace cosmic
