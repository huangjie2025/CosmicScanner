#include "models/repeatability_ss_mme_operator.h"

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace cosmic {
namespace {
using Clock=std::chrono::steady_clock;
double elapsed(const Clock::time_point& t) { return std::chrono::duration<double>(Clock::now()-t).count(); }
}

RepeatabilitySsMmeOperator::RepeatabilitySsMmeOperator(
    const RepeatabilitySsIndexMap& index, const RepeatabilitySsDesign& design,
    const Eigen::SparseMatrix<double>& a_inverse, const Eigen::MatrixXd& g_effect,
    const RepeatabilitySsFixedVc& parameters, RepeatabilitySsOperatorOptions options)
    : index_(&index), design_(&design), parameters_(parameters), options_(options),
      fixed_dimension_(design.x.cols()), animal_dimension_(index.nAnimals()),
      pe_dimension_(parameters.sigma_pe2>0.0?index.nPeEffects():0),
      has_pe_(parameters.sigma_pe2>0.0), a_inverse_(a_inverse) {
    if(a_inverse_.rows()!=animal_dimension_ || a_inverse_.cols()!=animal_dimension_)
        throw std::invalid_argument("repeatability operator A-inverse dimension mismatch");
    if(g_effect.rows()!=index.nGenotyped() || g_effect.cols()!=index.nGenotyped())
        throw std::invalid_argument("repeatability operator G_EFFECT dimension mismatch");
    if(!(parameters.sigma_a2>0) || !(parameters.sigma_e2>0) || parameters.sigma_pe2<0)
        throw std::invalid_argument("repeatability operator requires valid fixed VC");
    if(!(options_.tolerance>0) || options_.max_iterations<=0 || options_.selected_rhs_block_size<=0)
        throw std::invalid_argument("repeatability operator solver options are invalid");
    dimension_=fixed_dimension_+animal_dimension_+pe_dimension_;
    Eigen::LLT<Eigen::MatrixXd> factor(g_effect);
    if(factor.info()!=Eigen::Success) throw std::runtime_error("repeatability operator G_EFFECT is not SPD");
    g_effect_inverse_=factor.solve(Eigen::MatrixXd::Identity(g_effect.rows(),g_effect.cols()));
    genomic_precision_=std::make_unique<DenseMatrixAdapter>(g_effect_inverse_);
    a22_inverse_=std::make_unique<A22InverseOperator>(a_inverse_,index.genotypeToPedigree());
    h_inverse_=std::make_unique<HInverseOperator>(a_inverse_,genomic_precision_.get(),
                                                  a22_inverse_.get(),index.genotypeToPedigree(),1.0);
    preconditioner_diagonal_=Eigen::VectorXd::Zero(dimension_);
    for(int r=0;r<design.x.rows();++r) {
        const double w=design.weights(r); const int a=index.recordMap()[r].pedigree_index;
        preconditioner_diagonal_.head(fixed_dimension_).noalias() +=
            w*design.x.row(r).array().square().matrix().transpose();
        preconditioner_diagonal_(fixed_dimension_+a)+=w;
        if(has_pe_) preconditioner_diagonal_(fixed_dimension_+animal_dimension_+index.recordMap()[r].pe_index)+=w;
    }
    Eigen::VectorXd hd=Eigen::VectorXd::Zero(animal_dimension_);
    h_inverse_->add_diagonal_to(hd,parameters.sigma_e2/parameters.sigma_a2);
    preconditioner_diagonal_.segment(fixed_dimension_,animal_dimension_)+=hd;
    if(has_pe_) preconditioner_diagonal_.tail(pe_dimension_).array() += parameters.sigma_e2/parameters.sigma_pe2;
    if((preconditioner_diagonal_.array()<=0).any() || !preconditioner_diagonal_.allFinite())
        throw std::runtime_error("repeatability operator preconditioner is not positive");
    diagnostics_.dimension=dimension_; diagnostics_.a_inverse_nonzeros=a_inverse_.nonZeros();
    diagnostics_.h_inverse_effective_nonzeros=h_inverse_->nonZeros();
}

Eigen::VectorXd RepeatabilitySsMmeOperator::apply_Hinv(const Eigen::VectorXd& x) const {
    return h_inverse_->operator*(x);
}

Eigen::VectorXd RepeatabilitySsMmeOperator::apply_MME(const Eigen::VectorXd& x) const {
    if(x.size()!=dimension_) throw std::invalid_argument("repeatability apply_MME dimension mismatch");
    ++diagnostics_.mme_operator_applications;
    Eigen::VectorXd out=Eigen::VectorXd::Zero(dimension_);
    const auto b=x.head(fixed_dimension_); const auto a=x.segment(fixed_dimension_,animal_dimension_);
    for(int r=0;r<design_->x.rows();++r) {
        const auto& map=index_->recordMap()[r];
        double eta=design_->x.row(r).dot(b)+a(map.pedigree_index);
        if(has_pe_) eta+=x(fixed_dimension_+animal_dimension_+map.pe_index);
        const double weighted=design_->weights(r)*eta;
        out.head(fixed_dimension_).noalias() += design_->x.row(r).transpose()*weighted;
        out(fixed_dimension_+map.pedigree_index)+=weighted;
        if(has_pe_) out(fixed_dimension_+animal_dimension_+map.pe_index)+=weighted;
    }
    out.segment(fixed_dimension_,animal_dimension_).noalias() +=
        (parameters_.sigma_e2/parameters_.sigma_a2)*apply_Hinv(a);
    if(has_pe_) out.tail(pe_dimension_).noalias() +=
        (parameters_.sigma_e2/parameters_.sigma_pe2)*x.tail(pe_dimension_);
    return out;
}

Eigen::VectorXd RepeatabilitySsMmeOperator::rhs() const {
    Eigen::VectorXd out=Eigen::VectorXd::Zero(dimension_);
    for(int r=0;r<design_->x.rows();++r) {
        const auto& map=index_->recordMap()[r]; const double wy=design_->weights(r)*design_->y(r);
        out.head(fixed_dimension_).noalias() += design_->x.row(r).transpose()*wy;
        out(fixed_dimension_+map.pedigree_index)+=wy;
        if(has_pe_) out(fixed_dimension_+animal_dimension_+map.pe_index)+=wy;
    }
    return out;
}

Eigen::VectorXd RepeatabilitySsMmeOperator::precondition(const Eigen::VectorXd& x) const {
    return x.cwiseQuotient(preconditioner_diagonal_);
}

MatrixFreePEVOperator RepeatabilitySsMmeOperator::makeSolver() const {
    MatrixFreePEVOperator::Options o; o.tolerance=options_.tolerance; o.max_iterations=options_.max_iterations;
    return MatrixFreePEVOperator(dimension_,
        [this](const Eigen::VectorXd& x,Eigen::VectorXd& y){y=apply_MME(x);},
        [this](const Eigen::VectorXd& x,Eigen::VectorXd& y){y=precondition(x);},o);
}

Eigen::VectorXd RepeatabilitySsMmeOperator::solve_MME() {
    const auto t=Clock::now(); auto solver=makeSolver(); Eigen::VectorXd out=solver.apply(rhs());
    diagnostics_.solve_seconds=elapsed(t); diagnostics_.solve_iterations=solver.lastSolveInfo().iterations;
    diagnostics_.solve_relative_residual=solver.lastSolveInfo().relative_residual; return out;
}

Eigen::MatrixXd RepeatabilitySsMmeOperator::solve_selected(
    const std::vector<int>& positions,bool scale_as_pev) {
    for(int p:positions) if(p<0||p>=dimension_) throw std::invalid_argument("selected position out of range");
    const auto t=Clock::now(); Eigen::MatrixXd block(positions.size(),positions.size()); auto solver=makeSolver();
    for(int first=0;first<(int)positions.size();first+=options_.selected_rhs_block_size) {
        const int width=std::min(options_.selected_rhs_block_size,(int)positions.size()-first);
        Eigen::MatrixXd E=Eigen::MatrixXd::Zero(dimension_,width);
        for(int j=0;j<width;++j) E(positions[first+j],j)=1.;
        Eigen::MatrixXd columns=solver.apply(E);
        for(int i=0;i<(int)positions.size();++i) block.block(i,first,1,width)=columns.row(positions[i]);
    }
    block=.5*(block+block.transpose()); if(scale_as_pev) block*=parameters_.sigma_e2;
    diagnostics_.selected_rhs_count+=positions.size(); diagnostics_.selected_seconds+=elapsed(t); return block;
}

Eigen::SparseMatrix<double> RepeatabilitySsMmeOperator::materialize_sparse_MME(double drop) const {
    std::vector<Eigen::Triplet<double>> trips;
    for(int j=0;j<dimension_;++j) {
        Eigen::VectorXd e=Eigen::VectorXd::Zero(dimension_); e(j)=1.; Eigen::VectorXd col=apply_MME(e);
        for(int i=0;i<dimension_;++i) if(std::abs(col(i))>drop) trips.emplace_back(i,j,col(i));
    }
    Eigen::SparseMatrix<double> result(dimension_,dimension_); result.setFromTriplets(trips.begin(),trips.end()); return result;
}

void RepeatabilitySsMmeOperator::apply_genotype_block(
    const Eigen::Ref<const Eigen::MatrixXd>& block,const Eigen::VectorXd& q,double sraw,
    Eigen::Ref<Eigen::VectorXd> effects) const {
    if(block.rows()!=q.size() || effects.size()!=block.cols() || !(sraw>0))
        throw std::invalid_argument("apply_genotype_block dimension/scaling mismatch");
    effects.noalias()=block.transpose()*q/sraw;
}

Eigen::VectorXd RepeatabilitySsMmeOperator::stream_snp_prediction_error_variance(
    const Eigen::MatrixXd& M,double sraw,int block_size) {
    if(M.rows()!=index_->nGenotyped() || !(sraw>0) || block_size<=0)
        throw std::invalid_argument("stream SNP uncertainty input mismatch");
    Eigen::VectorXd out(M.cols()); auto solver=makeSolver();
    for(int first=0;first<M.cols();first+=block_size) for(int j=first;j<std::min<int>(M.cols(),first+block_size);++j) {
        Eigen::VectorXd b=g_effect_inverse_*M.col(j)/sraw;
        Eigen::VectorXd e=Eigen::VectorXd::Zero(dimension_);
        for(int g=0;g<index_->nGenotyped();++g)
            e(fixed_dimension_+index_->pedigreeIndexForGenotype(g))=b(g);
        Eigen::VectorXd x=solver.apply(e); out(j)=parameters_.sigma_e2*e.dot(x);
    }
    return out;
}

} // namespace cosmic
