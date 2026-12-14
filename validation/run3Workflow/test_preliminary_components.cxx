#include "src/Run3PairVariation.h"
#include "plotting/CoherentResponseReplica.h"
#include "plotting/Run3BackgroundFactors.h"
#include "plotting/EECHistogramManager.h"
#include <TH1D.h>
#include <TH2D.h>
#include <TMatrixD.h>
#include <fstream>
#include <iostream>
#include <filesystem>
#include <cmath>
#include <stdexcept>
void Require(bool x,const char* m){if(!x)throw std::runtime_error(m);}
template<class F>void Reject(F f){bool threw=false;try{f();}catch(const std::exception&){threw=true;}Require(threw,"Expected explicit rejection");}
int main(){
 TH1::AddDirectory(false);
 auto v=EECRun3Pair::Vary(2,0,.1);Require(v.first<2&&v.second>2,"Pair variation direction");
 v=EECRun3Pair::Vary(.8,0,.1);Require(v.first<.8&&v.second>.8,"Ratios above unity must remain usable");
 Require(EECRun3Pair::Vary(2,0,0).first==2,"Zero amplitude nominal invariance");
 Reject([]{EECRun3Pair::Vary(10,0,.5);});Reject([]{EECRun3Pair::Vary(2,-.1,0);});
 TH1D m("m","",2,0,2),t("t","",2,0,2);TH2D a("a","",2,0,2,2,0,2);
 for(int i=1;i<=2;++i)for(int j=1;j<=2;++j){a.SetBinContent(i,j,100*i*j);a.SetBinError(i,j,std::sqrt(100*i*j));}
 for(int i=1;i<=2;++i){double sum=0,var=0;for(int j=1;j<=2;++j){sum+=a.GetBinContent(i,j);var+=std::pow(a.GetBinError(i,j),2);}m.SetBinContent(i,sum);m.SetBinError(i,std::sqrt(var));t.SetBinContent(i,sum);t.SetBinError(i,std::sqrt(var));}
 TH1D m2(m),t2(t);TH2D a2(a);TRandom3 rng(123),rng2(123);
 EECResponseStatistics::Randomize(m,t,a,rng);EECResponseStatistics::Randomize(m2,t2,a2,rng2);
 for(int i=1;i<=2;++i){double sum=0;for(int j=1;j<=2;++j)sum+=a.GetBinContent(i,j);Require(std::abs(m.GetBinContent(i)-sum)<1e-4,"Coherent measured total");Require(m.GetBinContent(i)==m2.GetBinContent(i),"Replica reproducibility");}
 for(int j=1;j<=2;++j){double sum=0;for(int i=1;i<=2;++i)sum+=a.GetBinContent(i,j);Require(std::abs(t.GetBinContent(j)-sum)<1e-4,"Coherent truth total");}
 m.SetBinError(1,0);Reject([&]{EECResponseStatistics::Randomize(m,t,a,rng);});
 Run3BackgroundFactors factors;Require(std::string(factors.Status())=="NOT_EVALUATED_MISSING_INPUT","Missing background status");Reject([&]{factors.Get({0,30},{40,80},2);});
 const auto path=std::filesystem::temp_directory_path()/"eec-test-background-factors.txt";
 {std::ofstream out(path);out<<"EEC_RUN3_BACKGROUND_V1\nsystem OO\npower 1\nconvention multiply_after_unfolded_over_raw\nstatus EVALUATED_DATA\nprovenance SYNTHETIC_TEST_ONLY\nchannel 0 30 40 80 2 1 .9 1.1\n";}
 factors.Load(path.string(),"OO",1);Require(factors.Get({0,30},{40,80},2)==1,"Evaluated unity is accepted");Require(factors.Get({0,30},{40,80},2,3)==1.1,"Lower S/B gives larger background multiplier");Reject([&]{factors.Get({30,50},{40,80},2);});Reject([&]{factors.Load(path.string(),"pp",1);});std::filesystem::remove(path);
 double edges[]={0,.1,.4,.8};TH1D u("u","",3,edges),b("b","",3,edges),n("n","",3,edges),scaled("scaled","",3,edges);
 TMatrixD cov(3,3),normCov(3,3),scaledCov(3,3);cov.Zero();
 for(int i=1;i<=3;++i){u.SetBinContent(i,4-i);b.SetBinContent(i,.5*i);cov(i-1,i-1)=.01*i;}
 EECHistogramManager::PropagateCovarianceSubtractionAndNormalization(&u,&cov,&b,nullptr,&n,&normCov,0,.4);
 auto u2=u,b2=b;u2.Scale(1.21);b2.Scale(1.21);auto cov2=cov;cov2*=std::pow(1.21,2);
 EECHistogramManager::PropagateCovarianceSubtractionAndNormalization(&u2,&cov2,&b2,nullptr,&scaled,&scaledCov,0,.4);
 for(int i=1;i<=3;++i)Require(std::abs(n.GetBinContent(i)-scaled.GetBinContent(i))<1e-12,"Nonzero uniform single-track scale cancels after common normalization");
 double area=0,variance=0;for(int i=0;i<2;++i){area+=n.GetBinContent(i+1)*n.GetBinWidth(i+1);for(int j=0;j<2;++j)variance+=normCov(i,j)*n.GetBinWidth(i+1)*n.GetBinWidth(j+1);}
 Require(std::abs(area-1)<1e-12&&std::abs(variance)<1e-12,"Normalization covariance constraint");Require(n.GetBinContent(3)<0,"Negative subtracted bin must not be clipped");
 std::cout<<"PASS pair plumbing, missing input, coherent response totals, seeded replicas, evaluated background unity, normalization and uniform-scale cancellation\n";
}
