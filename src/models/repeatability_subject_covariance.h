#pragma once

#include "models/repeatability_single_step_model.h"
#include <Eigen/Dense>
#include <cmath>
#include <stdexcept>

namespace cosmic {

// Rotate sqrt(W)[X,y] into weighted animal means and within-animal
// contrasts. Within-animal contrasts have covariance Ve*I and can be
// represented by their cross-product without storing a record-square matrix.
struct RepeatabilitySubjectData {
    Eigen::MatrixXd means, within;
    Eigen::VectorXd weight;
    std::vector<int> animals, subject;
    double log_weights = 0;
    Eigen::Index n, p;

    RepeatabilitySubjectData(const RepeatabilitySsIndexMap& index,
                            const RepeatabilitySsDesign& design,
                            const std::vector<int>* keep = nullptr)
        : n(keep ? keep->size() : design.y.size()), p(design.x.cols()) {
        const auto row = [keep](Eigen::Index i) { return keep ? (*keep)[i] : i; };
        std::vector<int> rank(index.nAnimals(),-1);
        std::vector<int> additive_for_pe(index.nPeEffects(),-1);
        std::vector<int> pe_for_additive(index.nAnimals(),-1);
        subject.reserve(n);
        for (Eigen::Index r=0;r<n;++r) {
            const auto& record = index.recordMap()[row(r)];
            const int i = record.pedigree_index, pe = record.pe_index;
            if ((additive_for_pe.at(pe)>=0 && additive_for_pe[pe]!=i) ||
                (pe_for_additive.at(i)>=0 && pe_for_additive[i]!=pe))
                throw std::invalid_argument("Subject compression requires matching additive and PE incidence");
            additive_for_pe[pe]=i;
            pe_for_additive[i]=pe;
            if (rank[i]<0) { rank[i]=animals.size(); animals.push_back(i); }
            subject.push_back(rank[i]);
        }
        means=Eigen::MatrixXd::Zero(animals.size(),p+1);
        weight=Eigen::VectorXd::Zero(animals.size());
        for (Eigen::Index i=0;i<n;++i) {
            const auto j=subject[i];
            const double w=design.weights(row(i));
            weight(j)+=w;
            log_weights+=std::log(w);
            means.row(j).head(p).noalias()+=w*design.x.row(row(i));
            means(j,p)+=w*design.y(row(i));
        }
        means.array().colwise()/=weight.array();
        within=Eigen::MatrixXd::Zero(p+1,p+1);
        Eigen::MatrixXd block(std::min<Eigen::Index>(1024,n),p+1);
        for (Eigen::Index start=0;start<n;start+=block.rows()) {
            const Eigen::Index rows=std::min(block.rows(),n-start);
            for (Eigen::Index r=0;r<rows;++r) {
                const Eigen::Index i=start+r;
                const int j=subject[i];
                const double sw=std::sqrt(design.weights(row(i)));
                block.row(r).head(p)=sw*(design.x.row(row(i))-means.row(j).head(p));
                block(r,p)=sw*(design.y(row(i))-means(j,p));
            }
            within.selfadjointView<Eigen::Lower>().rankUpdate(block.topRows(rows).transpose());
        }
        within=within.selfadjointView<Eigen::Lower>().toDenseMatrix();
        // Subtract intercept multiples to preserve the fixed-effect span
        // and determinant while avoiding cancellation with raw ages/dates.
        if ((design.x.col(0).array()==1.).all())
            means.rightCols(p).rowwise()-=(weight.transpose()*means.rightCols(p)/weight.sum()).eval();
        means.array().colwise()*=weight.array().sqrt();
    }

    Eigen::MatrixXd additive(const Eigen::MatrixXd& h) const {
        Eigen::MatrixXd a(animals.size(),animals.size());
        const Eigen::VectorXd sw=weight.array().sqrt();
        for (Eigen::Index i=0;i<a.rows();++i)
            for (Eigen::Index j=0;j<=i;++j)
                a(i,j)=a(j,i)=sw(i)*h(animals[i],animals[j])*sw(j);
        return a;
    }
};

} // namespace cosmic
