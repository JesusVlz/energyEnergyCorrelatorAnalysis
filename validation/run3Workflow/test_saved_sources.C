#include "../../plotting/formRun3Ratio.C"
#include "../../plotting/collectRun3Source.C"
#include <iostream>
#include "../../plotting/assembleRun3Channels.C"
void fixture(const char* path,int nc,double scale){TFile f(path,"RECREATE");TParameter<double>("NormalizationLow",0).Write();TParameter<double>("NormalizationHigh",1).Write();for(int c=0;c<nc;++c){TH1D h(Form("eec_C%d_J40_80_T2_n1",c),"synthetic",2,0,1);h.SetBinContent(1,scale);h.SetBinContent(2,scale);h.Write();TMatrixD v(2,2);v(0,0)=v(1,1)=.04;v(0,1)=v(1,0)=-.04;v.Write(Form("eec_C%d_J40_80_T2_n1_cov",c));}}
void test_saved_sources(){
 TString d=Form("%s/eec-saved-sources-%d/",gSystem->TempDirectory(),gSystem->GetPid());gSystem->mkdir(d,true);
 fixture(d+"OO.root",3,1);fixture(d+"pp.root",1,1);fixture(d+"up.root",3,1.1);fixture(d+"down.root",3,.95);
 formRun3Ratio(d+"OO.root",d+"pp.root",d+"ratio.root");TFile ratio(d+"ratio.root");auto* v=dynamic_cast<TMatrixD*>(ratio.Get("ratio_cov_shared_pp_J40_80_T2_n1"));if(!v||std::abs((*v)(0,2)-.04)>1e-10)throw std::runtime_error("Shared pp centrality covariance missing");
 std::ofstream list((d+"variations.txt").Data());list<<d<<"up.root\n"<<d<<"down.root\n";list.close();
 for(const char* kind:{"updown","replicas"})collectRun3Source(d+"OO.root",d+"variations.txt","SYNTHETIC_ONLY",kind,d+kind+".root");
 TFile envelope(d+"updown.root");auto* upper=dynamic_cast<TH1D*>(envelope.Get("eec_C0_J40_80_T2_n1_upper"));auto* lower=dynamic_cast<TH1D*>(envelope.Get("eec_C0_J40_80_T2_n1_lower"));if(!upper||!lower||std::abs(upper->GetBinContent(1)-.1)>1e-10||std::abs(lower->GetBinContent(1)+.05)>1e-10)throw std::runtime_error("Signed envelope failure");
 TFile replicas(d+"replicas.root");auto* cv=dynamic_cast<TMatrixD*>(replicas.Get("eec_C0_J40_80_T2_n1_source_cov"));if(!cv||std::abs((*cv)(0,0)-.01125)>1e-10)throw std::runtime_error("Replica spread differs");
 {TFile changed(d+"up.root","UPDATE");TParameter<double>("NormalizationHigh",.8).Write("NormalizationHigh",TObject::kOverwrite);}
 std::ofstream channels((d+"channels.txt").Data());
 {TFile source(d+"OO.root");for(int c=0;c<3;++c){TString path=d+Form("channel%d.root",c);TFile target(path,"RECREATE");for(const char* bound:{"NormalizationLow","NormalizationHigh"})source.Get(bound)->Write(bound);for(const char* suffix:{"","_cov"}){TString key=Form("eec_C%d_J40_80_T2_n1",c)+TString(suffix);source.Get(key)->Write(key);}channels<<path<<"\n";}}channels.close();
 assembleRun3Channels(d+"channels.txt",d+"assembled.root");{TFile assembled(d+"assembled.root");if(!assembled.Get("eec_C2_J40_80_T2_n1_cov"))throw std::runtime_error("Saved channel assembly lost an object");}
 bool rejected=false;try{collectRun3Source(d+"OO.root",d+"variations.txt","SYNTHETIC_ONLY","updown",d+"bad.root");}catch(const std::exception&){rejected=true;}if(!rejected)throw std::runtime_error("Different normalization windows accepted");
 std::cout<<"PASS exact saved ratios, shared pp covariance, signed asymmetric source envelope, replica covariance, lossless channel assembly, mismatched-window rejection\n";
}
