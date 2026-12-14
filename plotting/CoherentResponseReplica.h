#ifndef EEC_COHERENT_RESPONSE_REPLICA_H
#define EEC_COHERENT_RESPONSE_REPLICA_H
#include <TH1D.h>
#include <TH2D.h>
#include <TRandom3.h>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <vector>
namespace EECResponseStatistics {
inline void SameAxis(const TAxis& a,const TAxis& b){
  if(a.GetNbins()!=b.GetNbins())throw std::invalid_argument("Response replica axis dimensions differ");
  for(int i=1;i<=a.GetNbins()+1;++i)if(std::abs(a.GetBinLowEdge(i)-b.GetBinLowEdge(i))>1e-6)throw std::invalid_argument("Response replica axes differ");
}
// AN 9.1.6 histogram approximation; NOT event-level covariance. Applicable when
// matched entries are a subset of totals with identical per-fill weights/Sumw2.
// Projection x=reco, y=truth; use in-range bins after explicit flow removal.
inline void Randomize(TH1D& measured,TH1D& truth,TH2D& matched,TRandom3& rng){
  SameAxis(*measured.GetXaxis(),*matched.GetXaxis());SameAxis(*truth.GetXaxis(),*matched.GetYaxis());
  const int nx=measured.GetNbinsX(),ny=truth.GetNbinsX();
  std::vector<double> fm(nx),fv(nx),mm(ny),mv(ny);
  auto residual=[](double total,double projection,const char* what){
    const double value=total-projection,tolerance=5e-5*std::max({1.,std::abs(total),std::abs(projection)});
    if(!std::isfinite(value) || value < -tolerance)throw std::runtime_error(std::string("NOT_EVALUATED_MISSING_INPUT: incompatible response component ")+what);
    return value<0?0.:value; // Floating-point subtraction roundoff only, recorded approximation.
  };
  for(int i=1;i<=nx;++i){double sum=0,var=0;for(int j=1;j<=ny;++j){sum+=matched.GetBinContent(i,j);var+=std::pow(matched.GetBinError(i,j),2);}
    fm[i-1]=residual(measured.GetBinContent(i),sum,"fake yield");fv[i-1]=residual(std::pow(measured.GetBinError(i),2),var,"fake Sumw2");}
  for(int j=1;j<=ny;++j){double sum=0,var=0;for(int i=1;i<=nx;++i){sum+=matched.GetBinContent(i,j);var+=std::pow(matched.GetBinError(i,j),2);}
    mm[j-1]=residual(truth.GetBinContent(j),sum,"miss yield");mv[j-1]=residual(std::pow(truth.GetBinError(j),2),var,"miss Sumw2");}
  // Gaussian draws follow AN 9.1.6. No negative-bin clipping or data fluctuation.
  for(int i=1;i<=nx;++i)for(int j=1;j<=ny;++j)matched.SetBinContent(i,j,rng.Gaus(matched.GetBinContent(i,j),matched.GetBinError(i,j)));
  for(int i=1;i<=nx;++i){double value=rng.Gaus(fm[i-1],std::sqrt(fv[i-1]));for(int j=1;j<=ny;++j)value+=matched.GetBinContent(i,j);measured.SetBinContent(i,value);}
  for(int j=1;j<=ny;++j){double value=rng.Gaus(mm[j-1],std::sqrt(mv[j-1]));for(int i=1;i<=nx;++i)value+=matched.GetBinContent(i,j);truth.SetBinContent(j,value);}
}
}
#endif
