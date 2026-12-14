#include "plotting/Run3IterationDiagnostics.h"
#include <RooUnfoldResponse.h>
#include <TH2D.h>
#include <iostream>
using namespace Run3Iteration;
void Near(double x,double y,double tolerance=1.e-7){Require(std::abs(x-y)<tolerance*std::max({1.,std::abs(x),std::abs(y)}),"Numeric diagnostic regression");}
int main(){
 TMatrixD covariance(3,3);covariance.Zero();for(int i=0;i<3;++i)for(int j=0;j<3;++j)covariance(i,j)=(i+1.)*(j+1.);auto shape=Normalize({1,2,3},{0,.1,.3,.8},covariance,1,3);for(int i=0;i<3;++i)for(int j=0;j<3;++j)Near(shape.covariance(i,j),0);Near(shape.density[0]*.1+shape.density[1]*.2+shape.density[2]*.5,1);
 TMatrixD unit(3,3);unit.UnitMatrix();shape=Normalize({1,2,3},{0,.1,.3,.8},unit,1,3);auto q=Chi2({.1,-.1,0},shape.covariance);Require(q.rank==2,"Normalization null mode not retained");auto zero=DifferenceCovariance(unit,unit,unit);Near(zero(0,0),0);Require(zero(0,0)!=2,"Same-data cross-iteration covariance omitted");
 TH1D m("m","",2,0,2),t("t","",2,0,2),data("data","",2,0,2);TH2D a("a","",2,0,2,2,0,2);a.SetBinContent(1,1,70);a.SetBinContent(2,1,10);a.SetBinContent(1,2,20);a.SetBinContent(2,2,60);m.SetBinContent(1,95);m.SetBinContent(2,77);t.SetBinContent(1,100);t.SetBinContent(2,100);data.SetBinContent(1,103);data.SetBinContent(2,88);data.SetBinError(1,10);data.SetBinError(2,9);TMatrixD v(2,2);v(0,0)=100;v(1,1)=81;v(0,1)=v(1,0)=12;
 RooUnfoldResponse response(&m,&t,&a);Bayes bayes(&response,&data,3);bayes.SetMeasuredCov(v);auto* h=bayes.Hunfold(RooUnfolding::kCovariance);auto jac=bayes.MeasuredJacobian(2,2);auto propagated=Propagate(jac,v);auto saved=bayes.Eunfold(RooUnfolding::kCovariance);for(int i=0;i<2;++i)for(int j=0;j<2;++j)Near(propagated(i,j),saved(i,j));
 for(int j=0;j<2;++j){double step=1.e-3;auto plus=data,minus=data;plus.SetBinContent(j+1,data.GetBinContent(j+1)+step);minus.SetBinContent(j+1,data.GetBinContent(j+1)-step);Bayes up(&response,&plus,3),down(&response,&minus,3);auto* hu=up.Hunfold();auto* hd=down.Hunfold();for(int i=0;i<2;++i)Near(jac(i,j),(hu->GetBinContent(i+1)-hd->GetBinContent(i+1))/(2*step),1.e-5);}
 Require(h,"Missing test unfolding");std::cout<<"PASS native normalization, singular covariance, same-data differences, RooUnfold derivative covariance and finite differences with fakes/misses\n";
}
