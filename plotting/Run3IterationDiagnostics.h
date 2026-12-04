#ifndef RUN3_ITERATION_DIAGNOSTICS_H
#define RUN3_ITERATION_DIAGNOSTICS_H
#include <TH1D.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TVectorD.h>
#include <RooUnfoldBayes.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
// Diagnostics use the pinned RooUnfold 3.0.5 derivative. No change to its solver.
namespace Run3Iteration {
inline void Require(bool yes,const char* message){if(!yes)throw std::runtime_error(message);}
class Bayes : public RooUnfoldBayes {
public:
 using RooUnfoldBayes::RooUnfoldBayes;
 TMatrixD MeasuredJacobian(int truthBins,int measuredBins) const {
  Require(_dnCidnEj.GetNrows()>=truthBins && _dnCidnEj.GetNcols()==measuredBins,"Pinned RooUnfold measured derivative layout differs");
  return _dnCidnEj.GetSub(0,truthBins-1,0,measuredBins-1);
 }
};
inline TMatrixD Propagate(const TMatrixD& jacobian,const TMatrixD& covariance){
 Require(jacobian.GetNcols()==covariance.GetNrows() && covariance.GetNrows()==covariance.GetNcols(),"Covariance/Jacobian dimensions differ");
 TMatrixD transpose(TMatrixD::kTransposed,jacobian);return jacobian*covariance*transpose;
}
struct Shape {std::vector<double> density;TMatrixD jacobian,covariance;double integral=0;};
inline Shape Normalize(const std::vector<double>& counts,const std::vector<double>& edges,const TMatrixD& covariance,int first,int last){
 const int n=counts.size();Require(int(edges.size())==n+1 && first>=1&&last<=n&&first<=last,"Invalid native normalization window");
 Require(covariance.GetNrows()==n&&covariance.GetNcols()==n,"Invalid slice covariance");
 Shape out;out.density.resize(n);out.jacobian.ResizeTo(n,n);out.jacobian.Zero();
 for(int i=first-1;i<last;++i)out.integral+=counts[i];
 Require(std::isfinite(out.integral)&&out.integral>0,"Nonpositive normalization integral");
 for(int i=0;i<n;++i){double width=edges[i+1]-edges[i];Require(width>0&&std::isfinite(counts[i]),"Invalid native bin/value");out.density[i]=counts[i]/out.integral/width;
  for(int j=0;j<n;++j)out.jacobian(i,j)=((i==j?1.:0.)/out.integral-((j>=first-1&&j<last)?counts[i]/(out.integral*out.integral):0.))/width;
 }
 out.covariance.ResizeTo(n,n);out.covariance=Propagate(out.jacobian,covariance);return out;
}
struct Quadratic {double value=0;int rank=0;};
inline Quadratic Chi2(const std::vector<double>& difference,const TMatrixD& covariance){
 const int n=difference.size();Require(covariance.GetNrows()==n&&covariance.GetNcols()==n,"Invalid quadratic dimensions");
 TMatrixDSym symmetric(n);for(int i=0;i<n;++i)for(int j=0;j<n;++j)symmetric(i,j)=.5*(covariance(i,j)+covariance(j,i));
 TMatrixDSymEigen eigen(symmetric);auto values=eigen.GetEigenValues();auto vectors=eigen.GetEigenVectors();double scale=0;for(int i=0;i<n;++i)scale=std::max(scale,std::abs(values[i]));Quadratic result;
 for(int k=0;k<n;++k){Require(values[k]>=-1.e-9*scale,"Materially negative covariance eigenvalue");if(values[k]<=1.e-10*scale)continue;double projection=0;for(int i=0;i<n;++i)projection+=vectors(i,k)*difference[i];result.value+=projection*projection/values[k];++result.rank;}
 return result;
}
inline TMatrixD DifferenceCovariance(const TMatrixD& current,const TMatrixD& previous,const TMatrixD& measured){Require(current.GetNrows()==previous.GetNrows()&&current.GetNcols()==previous.GetNcols(),"Iteration Jacobians differ");return Propagate(current-previous,measured);}
}
#endif
