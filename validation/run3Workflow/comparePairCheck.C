#include <TFile.h>
#include <THnSparse.h>
#include <TH1D.h>
#include <TVectorT.h>
#include <TNamed.h>
#include <TLegend.h>
#include <TGraph.h>
#include <TSystem.h>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <iomanip>
#include "../../plotting/JDrawer.h"
void comparePairCheck(const char* directory){
 try{
  TH1::AddDirectory(false);std::string dir=directory;TFile single((dir+"/single.root").c_str()),pair((dir+"/pair.root").c_str()),gen((dir+"/gen.root").c_str());
  for(auto* f:{&single,&pair,&gen})if(f->IsZombie())throw std::runtime_error("Missing bounded MC product");
  // These counters are identical only if reconstructed jet population and exposure agree.
  auto* exposure=dynamic_cast<TH1D*>(single.Get("eventQA/jetExposure"));if(!exposure)throw std::runtime_error("Missing reco jet exposure");
  for(auto* f:{&pair,&gen}){auto* other=dynamic_cast<TH1D*>(f->Get("eventQA/jetExposure"));if(!other)throw std::runtime_error("Missing common reco jets");for(int i=0;i<exposure->GetNcells();++i)if(exposure->GetBinContent(i)!=other->GetBinContent(i))throw std::runtime_error("Reco jet exposures differ");}
  auto* c=dynamic_cast<TVectorT<float>*>(pair.Get("JCard/CentralityBinEdges"));if(!c)throw std::runtime_error("Missing activity bins");
  TFile result((dir+"/pair-control.root").c_str(),"RECREATE");
  TNamed("Status","BOUNDED_COMMON_EXPOSURE_CONTROL; NOT_INDEPENDENT_CLOSURE_UNTIL_TRAINING_IDENTITIES_CHECKED").Write();
  TNamed("CovarianceTreatment","Individual native pair Sumw2 retained; numerator/gen shared-event covariance is unavailable; ratio error is NOT_EVALUATED, not assumed independent").Write();
  TNamed("TruthDefinition","RecoGen: same selected reconstructed jets, all selected charged generator particles; SubeventCut from saved card, no reco-track matching restriction").Write();
  std::ofstream csv(dir+"/pair-residuals.csv");csv<<std::setprecision(17)<<"centrality,jet_low,jet_high,dr_low,dr_high,single,paired,gen,single_variance,pair_variance,gen_variance,single_over_gen,pair_over_gen,support,inclusive_fallback_eec_fraction\n";
  JDrawer drawer;
  for(int ci=0;ci<c->GetNoElements()-1;++ci)for(double jl:{40.,80.,120.}){
   double jh=jl==40?80:jl+40;std::unique_ptr<TH1D> h[3];int k=0;
   for(auto* f:{&single,&pair,&gen}){
    auto* e=dynamic_cast<THnSparseF*>(f->Get("energyEnergyCorrelator"));if(!e)throw std::runtime_error("Missing native EEC");
    e->GetAxis(1)->SetRangeUser(jl+.001,jh-.001);e->GetAxis(2)->SetRangeUser(2.00001,299.99);e->GetAxis(3)->SetRangeUser((*c)[ci+1]+.001,(*c)[ci+2]-.001);
    e->GetAxis(4)->SetRange(1,1);e->GetAxis(5)->SetRange(0,e->GetAxis(5)->GetNbins()+1);e->GetAxis(6)->SetRange(1,1);
    h[k].reset(e->Projection(0,"E"));h[k]->SetDirectory(nullptr);h[k]->Scale(1,"width");h[k]->SetName(Form("%s_C%d_J%.0f",k==0?"single":k==1?"pair":"allgen",ci,jl));result.cd();h[k]->Write();++k;
   }
   auto* usage=dynamic_cast<THnSparseD*>(pair.Get("run3PairCorrectionUsage"));std::unique_ptr<TH1D> fallback,total;
   if(usage){
    usage->GetAxis(1)->SetRangeUser(jl+.001,jh-.001);usage->GetAxis(2)->SetRangeUser(2.00001,299.99);usage->GetAxis(3)->SetRangeUser((*c)[ci+1]+.001,(*c)[ci+2]-.001);usage->GetAxis(4)->SetRange(1,1);usage->GetAxis(5)->SetRange(0,usage->GetAxis(5)->GetNbins()+1);usage->GetAxis(6)->SetRange(1,1);usage->GetAxis(7)->SetRange(1,2);total.reset(usage->Projection(0));usage->GetAxis(7)->SetRange(2,2);fallback.reset(usage->Projection(0));}
   auto ratio=std::unique_ptr<TH1D>((TH1D*)h[1]->Clone(Form("ratio_C%d_J%.0f",ci,jl)));ratio->Reset();double ymax=1.1,ymin=0.;
   for(int i=1;i<=h[0]->GetNbinsX();++i){double g=h[2]->GetBinContent(i),s=h[0]->GetBinContent(i),p=h[1]->GetBinContent(i);double fallbackFraction=usage&&total->GetBinContent(i)>0?fallback->GetBinContent(i)/total->GetBinContent(i):0.;csv<<ci<<','<<jl<<','<<jh<<','<<h[0]->GetXaxis()->GetBinLowEdge(i)<<','<<h[0]->GetXaxis()->GetBinUpEdge(i)<<','<<s<<','<<p<<','<<g<<','<<std::pow(h[0]->GetBinError(i),2)<<','<<std::pow(h[1]->GetBinError(i),2)<<','<<std::pow(h[2]->GetBinError(i),2)<<','<<(g>0?s/g:0)<<','<<(g>0?p/g:0)<<','<<(g>0)<<','<<fallbackFraction<<'\n';if(g>0){ratio->SetBinContent(i,p/g);ymax=std::max(ymax,1.1*p/g);ymin=std::min(ymin,.9*p/g);}}
   result.cd();ratio->Write();
   TGraph singleRatio,pairRatio;singleRatio.SetLineColor(kBlue);pairRatio.SetLineColor(kRed);singleRatio.SetLineWidth(2);pairRatio.SetLineWidth(2);
   for(int i=1;i<=h[0]->GetNbinsX();++i)if(h[2]->GetBinContent(i)>0){double x=h[2]->GetBinCenter(i);double s=h[0]->GetBinContent(i)/h[2]->GetBinContent(i);double p=h[1]->GetBinContent(i)/h[2]->GetBinContent(i);singleRatio.SetPoint(singleRatio.GetN(),x,s);pairRatio.SetPoint(pairRatio.GetN(),x,p);ymax=std::max({ymax,1.1*s,1.1*p});}
   singleRatio.Write(Form("single_over_gen_C%d_J%.0f",ci,jl));pairRatio.Write(Form("pair_over_gen_C%d_J%.0f",ci,jl));
   ratio->SetMinimum(ymin);ratio->SetMaximum(ymax);drawer.DrawHistogram(ratio.get(),"#Delta r","Reco / all gen; common exposure",Form("CMS Simulation; bounded control, C%d, %.0f-%.0f GeV",ci,jl,jh),"AXIS");singleRatio.Draw("L SAME");pairRatio.Draw("L SAME");TLegend legend(.45,.72,.9,.88);legend.AddEntry(&singleRatio,"Single-track only","l");legend.AddEntry(&pairRatio,"Single-track + pair","l");legend.Draw();gPad->GetCanvas()->SaveAs((dir+Form("/pair-control_C%d_J%.0f.pdf",ci,jl)).c_str());
   for(auto& shape:h){const int lo=shape->FindFixBin(.005+1e-9),hi=shape->FindFixBin(.4-1e-9);double area=shape->Integral(lo,hi,"width");if(area>0){shape->Scale(1/area);shape->Write((std::string(shape->GetName())+"_shape_control").c_str());}}
  }
  result.Close();gSystem->Exit(0);
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';gSystem->Exit(1);}
}
