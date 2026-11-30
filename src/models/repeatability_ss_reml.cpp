#include "models/repeatability_ss_reml.h"
#include "models/repeatability_vce_refinement.h"
#include "models/repeatability_subject_covariance.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace cosmic {
namespace {
using Clock=std::chrono::steady_clock;
double secondsSince(const Clock::time_point& t){return std::chrono::duration<double>(Clock::now()-t).count();}
double condition(const Eigen::MatrixXd& x) {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(.5*(x+x.transpose()));
    if(es.info()!=Eigen::Success)return std::numeric_limits<double>::infinity();
    const double hi=es.eigenvalues().cwiseAbs().maxCoeff(),lo=es.eigenvalues().cwiseAbs().minCoeff();
    return lo>0?hi/lo:std::numeric_limits<double>::infinity();
}
double logdetLlt(const Eigen::LLT<Eigen::MatrixXd>& f) {
    return 2.0*f.matrixL().toDenseMatrix().diagonal().array().log().sum();
}
}

RepeatabilitySsRemlOptimizer::RepeatabilitySsRemlOptimizer(
    const RepeatabilitySsIndexMap& index,const RepeatabilitySsDesign& design,
    const RepeatabilitySsRelationships& relationships,RepeatabilitySsRemlOptions options)
    :index_(&index),design_(&design),options_(options) {
    const int n=index.nRecords();
    if(n<=design.x.cols())throw std::invalid_argument("REML requires n_records > fixed-effect rank");
    if(design.rank!=design.x.cols())throw std::invalid_argument("REML fixed-effect design is rank deficient");
    if(relationships.h.rows()!=index.nAnimals())throw std::invalid_argument("REML H dimension mismatch");
    if(options.max_iterations<=0||options.max_step_halvings<0||!(options.minimum_variance>0))
        throw std::invalid_argument("REML optimizer options are invalid");
    derivative_a_=Eigen::MatrixXd::Zero(n,n); derivative_pe_=Eigen::MatrixXd::Zero(n,n);
    derivative_e_=Eigen::MatrixXd::Zero(n,n);
    for(int i=0;i<n;++i) {
        const auto& ri=index.recordMap()[i]; derivative_e_(i,i)=1.0/design.weights(i);
        for(int j=0;j<n;++j) {
            const auto& rj=index.recordMap()[j];
            derivative_a_(i,j)=relationships.h(ri.pedigree_index,rj.pedigree_index);
            derivative_pe_(i,j)=ri.pe_index==rj.pe_index?1.0:0.0;
        }
    }
}

Eigen::Vector3d RepeatabilitySsRemlOptimizer::vectorize(const RepeatabilitySsRemlParameters&p){return {p.sigma_a2,p.sigma_pe2,p.sigma_e2};}
RepeatabilitySsRemlParameters RepeatabilitySsRemlOptimizer::parameters(const Eigen::Vector3d&p){return {p(0),p(1),p(2)};}

int RepeatabilitySsRemlOptimizer::covarianceDerivativeRank() const {
    const int n = derivative_a_.rows();
    Eigen::MatrixXd packed(n * (n + 1) / 2, 3);
    int row = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j, ++row) {
            packed(row, 0) = derivative_a_(i, j);
            packed(row, 1) = derivative_pe_(i, j);
            packed(row, 2) = derivative_e_(i, j);
        }
    }
    for (int k = 0; k < packed.cols(); ++k) {
        const double norm = packed.col(k).norm();
        if (norm > 0.0) packed.col(k) /= norm;
    }
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(packed);
    qr.setThreshold(1e-10);
    return qr.rank();
}

RepeatabilitySsRemlEvaluation RepeatabilitySsRemlOptimizer::evaluate(
    const RepeatabilitySsRemlParameters&p) const {
    if(p.sigma_a2<0||p.sigma_pe2<0||!(p.sigma_e2>0)||!std::isfinite(p.sigma_a2+p.sigma_pe2+p.sigma_e2))
        throw std::invalid_argument("REML variance parameters are outside the admissible domain");
    Eigen::MatrixXd V=p.sigma_a2*derivative_a_+p.sigma_pe2*derivative_pe_+p.sigma_e2*derivative_e_;
    V=.5*(V+V.transpose()); Eigen::LLT<Eigen::MatrixXd> vf(V);
    if(vf.info()!=Eigen::Success)throw std::runtime_error("REML V Cholesky failed");
    const Eigen::MatrixXd vinv_x=vf.solve(design_->x); Eigen::MatrixXd xt=design_->x.transpose()*vinv_x;xt=.5*(xt+xt.transpose());
    Eigen::LLT<Eigen::MatrixXd> xf(xt);if(xf.info()!=Eigen::Success)throw std::runtime_error("REML X'V^-1X Cholesky failed");
    const auto apply_p = [&](const Eigen::VectorXd& rhs) -> Eigen::VectorXd {
        const Eigen::VectorXd solved = vf.solve(rhs);
        return (solved - vinv_x * xf.solve(design_->x.transpose() * solved)).eval();
    };
    RepeatabilitySsRemlEvaluation out;out.py=apply_p(design_->y);
    out.restricted_log_likelihood=-.5*((V.rows()-design_->x.cols())*std::log(2.0*M_PI)+logdetLlt(vf)+logdetLlt(xf)+design_->y.dot(out.py));
    const Eigen::MatrixXd* d[3]={&derivative_a_,&derivative_pe_,&derivative_e_};Eigen::VectorXd u[3];
    for(int i=0;i<3;++i){
        u[i]=(*d[i])*out.py;
        const Eigen::MatrixXd vinv_d = vf.solve(*d[i]);
        const Eigen::MatrixXd fixed_correction =
            xf.solve(vinv_x.transpose()*(*d[i])*vinv_x);
        const double trace_pd = vinv_d.trace() - fixed_correction.trace();
        out.score(i)=.5*(out.py.dot(u[i])-trace_pd);
    }
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)out.average_information(i,j)=.5*u[i].dot(apply_p(u[j]));
    out.average_information=.5*(out.average_information+out.average_information.transpose());
    out.v_condition_estimate=condition(V);out.ai_condition_estimate=condition(out.average_information);return out;
}

namespace {
template<class Evaluate>
RepeatabilitySsRemlResult optimizeRepeatabilityAi(
    const RepeatabilitySsRemlParameters& initial, const RepeatabilitySsRemlOptions& options,
    bool identifiable, bool standardized_score, const Evaluate& evaluate) {
    const auto pack = [](const Eigen::Vector3d& v) -> RepeatabilitySsRemlParameters {
        return {v(0),v(1),v(2)};
    };
    const auto begin=Clock::now();RepeatabilitySsRemlResult result;result.parameters=initial;
    if(!identifiable) {result.status=RepeatabilitySsRemlStatus::NOT_IDENTIFIABLE;result.message="REML covariance derivatives are linearly dependent";result.runtime_seconds=secondsSince(begin);return result;}
    Eigen::Vector3d theta=Eigen::Vector3d(initial.sigma_a2,initial.sigma_pe2,initial.sigma_e2);
    if((theta.array()<0).any()||theta(2)<=0){result.message="invalid REML initial variance parameters";result.runtime_seconds=secondsSince(begin);return result;}
    try {
      auto current=evaluate(pack(theta));
      for(int iter=0;iter<options.max_iterations;++iter) {
        RepeatabilitySsRemlIteration trace;trace.iteration=iter;trace.parameters=pack(theta);trace.restricted_log_likelihood=current.restricted_log_likelihood;trace.score=current.score;
        std::vector<int> free_components;
        for(int k=0;k<3;++k) if(k==2||theta(k)>options.minimum_variance||current.score(k)>0.0) free_components.push_back(k);
        Eigen::MatrixXd active_ai(free_components.size(),free_components.size());
        Eigen::VectorXd active_score(free_components.size());
        for(int i=0;i<(int)free_components.size();++i){active_score(i)=current.score(free_components[i]);for(int j=0;j<(int)free_components.size();++j)active_ai(i,j)=current.average_information(free_components[i],free_components[j]);}
        if (standardized_score) {
            // AI coupling can point out of the feasible cone even when a
            // bound component has a positive score. Re-solve on the face.
            while (true) {
                const Eigen::VectorXd trial = active_ai.ldlt().solve(active_score);
                auto blocked = free_components.end();
                for (int i=0;i<static_cast<int>(free_components.size());++i) {
                    const int k=free_components[i];
                    if (k<2 && theta(k)==0 && trial(i)<0) {
                        blocked=free_components.begin()+i;
                        break;
                    }
                }
                if (blocked==free_components.end()) break;
                free_components.erase(blocked);
                active_ai.resize(free_components.size(),free_components.size());
                active_score.resize(free_components.size());
                for (int i=0;i<active_ai.rows();++i) {
                    active_score(i)=current.score(free_components[i]);
                    for (int j=0;j<active_ai.cols();++j)
                        active_ai(i,j)=current.average_information(free_components[i],free_components[j]);
                }
            }
        }
        const double active_condition=condition(active_ai);Eigen::LDLT<Eigen::MatrixXd> ai(active_ai);
        if(ai.info()!=Eigen::Success||!ai.isPositive()||!std::isfinite(active_condition)||active_condition>options.maximum_ai_condition){
          result.status=RepeatabilitySsRemlStatus::NUMERICAL_FAILURE;result.message="AI matrix is non-positive or ill-conditioned";result.trajectory.push_back(trace);break;
        }
        Eigen::Vector3d step=Eigen::Vector3d::Zero();Eigen::VectorXd active_step=ai.solve(active_score);
        for(int i=0;i<(int)free_components.size();++i)step(free_components[i])=active_step(i);trace.proposed_step=step;
        if(!step.allFinite()){result.status=RepeatabilitySsRemlStatus::NUMERICAL_FAILURE;result.message="AI solve returned non-finite step";result.trajectory.push_back(trace);break;}
        bool accepted=false;double scale=1.;
        if (standardized_score)
            for (int k=0;k<2;++k)
                if (theta(k)>0 && step(k)<0) scale=std::min(scale,-theta(k)/step(k));Eigen::Vector3d candidate;RepeatabilitySsRemlEvaluation next;
        for(int half=0;half<=options.max_step_halvings;++half) {
          candidate=theta+scale*step;candidate(0)=std::max(0.0,candidate(0));candidate(1)=std::max(0.0,candidate(1));candidate(2)=std::max(options.minimum_variance,candidate(2));
          try {next=evaluate(pack(candidate));accepted=next.restricted_log_likelihood+options.likelihood_tolerance>=current.restricted_log_likelihood;}catch(const std::exception&){accepted=false;}
          if(accepted)break;scale*=.5;
        }
        trace.accepted_step_scale=accepted?scale:0.;result.trajectory.push_back(trace);
        if(!accepted){result.status=RepeatabilitySsRemlStatus::NUMERICAL_FAILURE;result.message="AI step-halving failed to find nondecreasing likelihood";break;}
        const double relative=(candidate-theta).norm()/(options.minimum_variance+theta.norm());
        theta=candidate;current=next;result.iterations=iter+1;
        Eigen::Vector3d projected_score=current.score;
        for(int k=0;k<2;++k)if(theta(k)<=options.minimum_variance&&projected_score(k)<0)projected_score(k)=0;
        const double score_scale = standardized_score ?
            (projected_score.array().abs() / current.average_information.diagonal().array().sqrt()).maxCoeff() :
            projected_score.norm()/(1.0+std::abs(current.restricted_log_likelihood));
        if(relative<=options.parameter_tolerance&&score_scale<=options.score_tolerance){result.converged=true;break;}
      }
      result.parameters=pack(theta);result.final_evaluation=current;
      result.boundary=theta(0)<=options.minimum_variance||theta(1)<=options.minimum_variance;
      if(result.converged){result.status=result.boundary?RepeatabilitySsRemlStatus::BOUNDARY_CONVERGED:RepeatabilitySsRemlStatus::CONVERGED;result.message=result.boundary?"REML converged at variance boundary":"REML converged";}
      else if(result.message.empty()){result.status=RepeatabilitySsRemlStatus::MAX_ITERATIONS;result.message="REML reached maximum iterations";}
      if(result.converged&&!result.boundary) {
        Eigen::LDLT<Eigen::Matrix3d> ai(result.final_evaluation.average_information);
        if(ai.info()==Eigen::Success&&ai.isPositive()&&result.final_evaluation.ai_condition_estimate<=options.maximum_ai_condition)
          result.parameter_se=ai.solve(Eigen::Matrix3d::Identity()).diagonal().cwiseMax(0.0).cwiseSqrt();
      }
    }catch(const std::exception&e){result.status=RepeatabilitySsRemlStatus::NUMERICAL_FAILURE;result.message=e.what();}
    result.runtime_seconds=secondsSince(begin);return result;
}


} // namespace

RepeatabilitySsRemlResult RepeatabilitySsRemlOptimizer::optimize(
    const RepeatabilitySsRemlParameters& initial) const {
    return optimizeRepeatabilityAi(initial,options_,covarianceDerivativeRank()==3,false,
        [this](const auto& point) { return evaluate(point); });
}

RepeatabilitySsRemlResult fitRepeatabilitySsReml(
    const RepeatabilitySsIndexMap& index, const RepeatabilitySsDesign& design,
    const RepeatabilitySsRelationships& relationships, const RepeatabilitySsRemlParameters& initial,
    const RepeatabilitySsRemlOptions& options) {
    const RepeatabilitySubjectData compressed(index,design);
    const Eigen::MatrixXd genetic = compressed.additive(relationships.h);
    const auto& w = compressed.weight;
    const auto& z = compressed.means;
    const auto& within = compressed.within;
    const auto p = compressed.p;
    const auto contrasts = compressed.n - z.rows();
    Eigen::Matrix3d gram;
    gram << genetic.squaredNorm(), genetic.diagonal().dot(w), genetic.trace(),
            genetic.diagonal().dot(w), w.squaredNorm(), w.sum(),
            genetic.trace(), w.sum(), compressed.n;
    const Eigen::Vector3d norm = gram.diagonal().cwiseSqrt();
    const bool identifiable = (norm.array()>0).all() &&
        (norm.cwiseInverse().asDiagonal()*gram*norm.cwiseInverse().asDiagonal())
            .fullPivLu().rank()==3;
    const auto evaluate = [&](const RepeatabilitySsRemlParameters& point) {
        const double ve = point.sigma_e2;
        Eigen::MatrixXd v = point.sigma_a2*genetic;
        v.diagonal().array() += point.sigma_pe2*w.array()+ve;
        Eigen::LLT<Eigen::MatrixXd> chol(v);
        if (chol.info()!=Eigen::Success) throw std::runtime_error("Subject covariance factorization failed");
        const Eigen::MatrixXd solved = chol.solve(z);
        const Eigen::MatrixXd cross = z.transpose()*solved + within/ve;
        Eigen::LLT<Eigen::MatrixXd> fixed(cross.topLeftCorner(p,p));
        if (fixed.info()!=Eigen::Success) throw std::runtime_error("REML fixed-effect factorization failed");
        const Eigen::VectorXd beta = fixed.solve(cross.topRightCorner(p,1));
        Eigen::VectorXd contrast(p+1);
        contrast << -beta,1.;
        const Eigen::VectorXd mean_residual = z*contrast;
        const Eigen::VectorXd residual = chol.solve(mean_residual);
        const Eigen::VectorXd within_residual = within*contrast;
        const double within_ss = contrast.dot(within_residual);
        const Eigen::MatrixXd vinv = chol.solve(Eigen::MatrixXd::Identity(v.rows(),v.cols()));
        const Eigen::MatrixXd sx = solved.leftCols(p);
        Eigen::MatrixXd u(v.rows(),3);
        u.col(0).noalias() = genetic*residual;
        u.col(1) = w.array()*residual.array();
        u.col(2) = residual;
        Eigen::MatrixXd fixed_u = sx.transpose()*u;
        fixed_u.col(2) += within_residual.head(p)/(ve*ve);
        const Eigen::MatrixXd weighted_sx = w.asDiagonal()*sx;
        const Eigen::MatrixXd a_sx = genetic*sx;

        RepeatabilitySsRemlEvaluation out;
        out.restricted_log_likelihood = -.5*((compressed.n-p)*std::log(2.*M_PI) +
            logdetLlt(chol) + contrasts*std::log(ve) - compressed.log_weights +
            logdetLlt(fixed) + mean_residual.dot(residual) + within_ss/ve);
        Eigen::Vector3d traces((vinv.array()*genetic.array()).sum(),
                               vinv.diagonal().dot(w),vinv.trace()+contrasts/ve);
        traces(0) -= fixed.solve(sx.transpose()*a_sx).trace();
        traces(1) -= fixed.solve(sx.transpose()*weighted_sx).trace();
        traces(2) -= fixed.solve(sx.transpose()*sx + within.topLeftCorner(p,p)/(ve*ve)).trace();
        out.score = .5*(u.transpose()*residual-traces);
        out.score(2) += .5*within_ss/(ve*ve);
        out.average_information = .5*(u.transpose()*chol.solve(u) - fixed_u.transpose()*fixed.solve(fixed_u));
        out.average_information(2,2) += .5*within_ss/(ve*ve*ve);
        out.average_information = .5*(out.average_information+out.average_information.transpose()).eval();
        out.ai_condition_estimate = condition(out.average_information);
        // Only subject means are needed for score diagnostics on this path.
        out.py = residual;
        return out;
    };
    return optimizeRepeatabilityAi(initial,options,identifiable,true,evaluate);
}

const char* toString(RepeatabilitySsRemlStatus s){switch(s){case RepeatabilitySsRemlStatus::CONVERGED:return "CONVERGED";case RepeatabilitySsRemlStatus::BOUNDARY_CONVERGED:return "BOUNDARY_CONVERGED";case RepeatabilitySsRemlStatus::BOUNDARY_UNRESOLVED:return "BOUNDARY_UNRESOLVED";case RepeatabilitySsRemlStatus::MAX_ITERATIONS:return "MAX_ITERATIONS";case RepeatabilitySsRemlStatus::NOT_IDENTIFIABLE:return "NOT_IDENTIFIABLE";case RepeatabilitySsRemlStatus::NUMERICAL_FAILURE:return "NUMERICAL_FAILURE";}return "UNKNOWN";}
} // namespace cosmic
