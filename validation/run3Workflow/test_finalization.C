#include "../../plotting/finalizeRun3Preliminary.C"
#include <TKey.h>
#include <iostream>
void test_finalization(TString input,TString directory){
 gSystem->mkdir(directory,true);TFile original(input);EECCard card(&original);
 TString factors=directory+"/synthetic-factors.txt";std::ofstream f(factors.Data());
 f<<"EEC_RUN3_BACKGROUND_V1\nsystem pp\npower 1\nconvention multiply_after_unfolded_over_raw\nstatus EVALUATED_DATA\nprovenance SYNTHETIC_TEST_ONLY\n";
 for(double low:{40.,80.,120.})f<<"channel -1 100 "<<low<<" "<<(low==40?80:low+40)<<" 2 1.1 .9 1.4\n";f.close();
 for(int variation:{0,3,4})finalizeRun3Preliminary(input,directory+Form("/final%d.root",variation),factors,.008,.39,0,variation);
 TFile nominal(directory+"/final0.root"),more(directory+"/final3.root"),less(directory+"/final4.root");int checked=0;
 for(double low:{40.,80.,120.}){
  TString key=Form("eec_C0_J%.0f_%.0f_T2_n1",low,low==40?80:low+40);auto* n=dynamic_cast<TH1D*>(nominal.Get(key));auto* bn=dynamic_cast<TH1D*>(nominal.Get(key+"_background"));auto* up=dynamic_cast<TH1D*>(more.Get(key+"_background"));auto* down=dynamic_cast<TH1D*>(less.Get(key+"_background"));
  auto* vn=dynamic_cast<TMatrixD*>(nominal.Get(key+"_cov"));if(!n||!bn||!up||!down||!vn)throw std::runtime_error("Missing final integration product");
  double area=0,areaVariance=0;for(int i=1;i<=n->GetNbinsX();++i){
   const double tolerance=1e-8*std::max(1.,std::abs(bn->GetBinContent(i)));
   if(std::abs(up->GetBinContent(i)-bn->GetBinContent(i)*1.4/1.1)>tolerance||std::abs(down->GetBinContent(i)-bn->GetBinContent(i)*.9/1.1)>tolerance)throw std::runtime_error("Background factor direction/convention differs");
   if(std::abs(up->GetBinError(i)-bn->GetBinError(i)*1.4/1.1)>tolerance)throw std::runtime_error("Background Sumw2 scaling differs");
   if(n->GetBinCenter(i)<.008||n->GetBinCenter(i)>.39)continue;area+=n->GetBinContent(i)*n->GetBinWidth(i);
   for(int j=1;j<=n->GetNbinsX();++j)if(n->GetBinCenter(j)>=.008&&n->GetBinCenter(j)<=.39)areaVariance+=(*vn)(i-1,j-1)*n->GetBinWidth(i)*n->GetBinWidth(j);
  }
  if(std::abs(area-1)>1e-8||std::abs(areaVariance)>1e-8)throw std::runtime_error("Normalization covariance constraint differs");++checked;
 }
 if(checked!=3||!nominal.Get("BackgroundFactorPayload"))throw std::runtime_error("Missing channel/provenance evidence");
 bool rejected=false;try{finalizeRun3Preliminary(input,directory+"/missing.root",directory+"/absent.txt",.008,.39);}catch(const std::exception&){rejected=true;}if(!rejected)throw std::runtime_error("Missing factors accepted");
 std::cout<<"PASS 3-channel native background factor nominal/up/down, Sumw2, common-window normalization covariance, missing-input rejection; SYNTHETIC SOFTWARE CHECK ONLY\n";
}
