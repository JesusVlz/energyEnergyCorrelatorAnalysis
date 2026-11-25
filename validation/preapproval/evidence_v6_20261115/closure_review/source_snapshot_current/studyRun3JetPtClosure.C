// Native one-dimensional jet-pT closure, using the same RooUnfoldBayes route
// as unfoldJetPtWithRooUnfoldOneDimensional.C, with explicit A/B inputs.
#include "Run3ResponsePlotTools.h"
#include "plotRun3JetQA.C"
// RooUnfold declarations are supplied by the loaded ROOT dictionary.
// LCG 107 ships its dictionary but omits implementation .tpp headers.
#include <TMatrixD.h>
#include <TGraphErrors.h>
R__LOAD_LIBRARY(libRooUnfold)

namespace Run3Closure {
using Run3ResponsePlot::Require;
void NoFlow(const TH1& h){
  for(int b=0;b<h.GetNcells();++b)if(h.IsBinUnderflow(b)||h.IsBinOverflow(b))
    Require(h.GetBinContent(b)==0 && h.GetBinError(b)==0,"Nonzero flow requires explicit treatment: "+TString(h.GetName()));
}
void Compare(TH1D& reference,const std::vector<TH1D*>& curves,const std::vector<std::string>& labels,
             const std::string& stem,const std::string& heading,const std::string& detail,
             const std::string& xt,const std::string& yt,const std::string& ratioTitle,bool logx=true,double displayLow=0,double displayHigh=0){
  Require(curves.size()==labels.size(),"Curve labels differ");
  TCanvas canvas("closure","",850,850);TPad top("top","",0,.30,1,1),bottom("bottom","",0,0,1,.30);
  top.SetLeftMargin(.17);top.SetRightMargin(.04);top.SetTopMargin(.055);top.SetBottomMargin(.014);top.SetTicks(1,1);top.SetLogx(logx);top.SetLogy();top.Draw();top.cd();
  std::vector<std::unique_ptr<TH1D>> density;std::vector<std::unique_ptr<TGraph>> ratios;
  const int colors[]={kRed,kBlue,kGreen+2,kMagenta,kCyan+2,kOrange+1};double ymin=1e99,ymax=0;bool signedBins=false;
  std::vector<TH1D*> all{&reference};all.insert(all.end(),curves.begin(),curves.end());
  for(size_t j=0;j<all.size();++j){
    auto h=Run3ResponsePlot::Copy(all[j]);h->Scale(1.,"width");h->SetLineColor(j?colors[(j-1)%6]:kBlack);h->SetMarkerColor(h->GetLineColor());h->SetLineWidth(2);h->SetMarkerStyle(kOpenCircle);h->SetMarkerSize(.65);
    for(int b=1;b<=h->GetNbinsX();++b){if(displayHigh>displayLow && (h->GetBinCenter(b)<displayLow || h->GetBinCenter(b)>displayHigh))continue;double w=h->GetBinContent(b);if(w<0)signedBins=true;if(w>0)ymin=std::min(ymin,w);ymax=std::max(ymax,w+h->GetBinError(b));}
    density.push_back(std::move(h));
  }
  Require(ymax>0,"No supported closure spectrum");top.SetLogy(!signedBins);
  auto frame=Run3ResponsePlot::Copy(density[0].get());frame->Reset();frame->SetMinimum(signedBins?density[0]->GetMinimum()*1.2:ymin/12.);frame->SetMaximum(ymax*25.);if(displayHigh>displayLow)frame->GetXaxis()->SetRangeUser(displayLow,displayHigh);frame->GetXaxis()->SetTitle(xt.c_str());frame->GetYaxis()->SetTitle(yt.c_str());Run3Plot::Axes(*frame,false,true);frame->Draw("AXIS");
  for(auto& h:density)h->DrawCopy("E1 SAME");
  TLegend legend(.38,.48,.95,.94);legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextFont(42);legend.SetTextSize(.026);legend.SetMargin(.09);
  legend.AddEntry((TObject*)nullptr,"CMS Simulation Preliminary","");legend.AddEntry((TObject*)nullptr,heading.c_str(),"");legend.AddEntry((TObject*)nullptr,detail.c_str(),"");legend.AddEntry(density[0].get(),ratioTitle=="Ratio to truth"?"Held-out generator reference":"Held-out reconstructed reference","lp");
  for(size_t j=0;j<labels.size();++j)legend.AddEntry(density[j+1].get(),labels[j].c_str(),"lp");legend.Draw();
  canvas.cd();bottom.SetLeftMargin(.17);bottom.SetRightMargin(.04);bottom.SetTopMargin(.015);bottom.SetBottomMargin(.30);bottom.SetTicks(1,1);bottom.SetLogx(logx);bottom.Draw();bottom.cd();
  auto rframe=Run3ResponsePlot::Copy(&reference);rframe->Reset();double rlo=1.,rhi=1.;for(auto* curve:curves)for(int bin=1;bin<=reference.GetNbinsX();++bin)if(reference.GetBinContent(bin)>0 && (!(displayHigh>displayLow) || (reference.GetBinCenter(bin)>=displayLow && reference.GetBinCenter(bin)<=displayHigh))){double r=curve->GetBinContent(bin)/reference.GetBinContent(bin);Require(std::isfinite(r),"Nonfinite ratio");rlo=std::min(rlo,r);rhi=std::max(rhi,r);}double pad=std::max(.05,.12*(rhi-rlo));rframe->SetMinimum(rlo-pad);rframe->SetMaximum(rhi+pad);if(displayHigh>displayLow)rframe->GetXaxis()->SetRangeUser(displayLow,displayHigh);rframe->GetXaxis()->SetTitle(xt.c_str());rframe->GetYaxis()->SetTitle(ratioTitle.c_str());Run3Plot::Axes(*rframe,true,true);rframe->Draw("AXIS");
  for(size_t j=0;j<curves.size();++j){auto graph=std::make_unique<TGraph>();graph->SetLineColor(colors[j%6]);graph->SetLineWidth(2);
    for(int b=1;b<=reference.GetNbinsX();++b)if(reference.GetBinContent(b)>0 && (!(displayHigh>displayLow) || (reference.GetBinCenter(b)>=displayLow && reference.GetBinCenter(b)<=displayHigh)))graph->SetPoint(graph->GetN(),reference.GetBinCenter(b),curves[j]->GetBinContent(b)/reference.GetBinContent(b));
    graph->Draw("L SAME");ratios.push_back(std::move(graph));}
  TLine unity(displayHigh>displayLow?displayLow:reference.GetXaxis()->GetXmin(),1,displayHigh>displayLow?displayHigh:reference.GetXaxis()->GetXmax(),1);unity.SetLineStyle(3);unity.Draw();
  canvas.SaveAs((stem+".png").c_str());canvas.SaveAs((stem+".pdf").c_str());
  TFile out((stem+".root").c_str(),"RECREATE");reference.Write("reference_counts");
  for(size_t j=0;j<curves.size();++j){curves[j]->Write(Form("curve_%zu_counts",j));ratios[j]->Write(Form("ratio_%zu",j));TNamed(Form("label_%zu",j),labels[j].c_str()).Write();}
  TNamed("ratio_uncertainty","Central values only; no independent truth/reco/unfolded error assumption. Zero-reference bins omitted.").Write();TNamed("definition",detail.c_str()).Write();canvas.Write("canvas");
}
}

void studyRun3JetPtClosure(const char* foldA,const char* foldB,const char* output,double low,double high,
                          double exposureAtoB,double exposureBtoA){
  using namespace Run3ResponsePlot;using namespace Run3Closure;
  gROOT->SetBatch(true);TH1::AddDirectory(false);gStyle->SetOptStat(0);
  Input a(foldA,output,low,high,2,1),b(foldB,output,low,high,2,1);
  Require(std::string(foldA)!=foldB,"Independent input files required");
  for(const char* key:{"Run3JetID","ApplyJetVeto","MinJetPtUnfoldingReco","MinJetPtUnfoldingTruth","JetPtWeight","JetUncertainty","MaxJetPtCut"})Require(Scalar(*a.file,key)==Scalar(*b.file,key),TString("Fold setting differs: ")+key);
  std::ofstream status(std::string(output)+"/jet_pt_status.csv");status<<"split,status,reason\n";
  std::unique_ptr<TH1D> measured[2],truth[2];std::unique_ptr<TH2D> counts[2];Input* inputs[]={&a,&b};
  for(int s=0;s<2;++s){auto& in=*inputs[s];
    measured[s]=Copy(in.manager->GetHistogramJetPtOneDimensionalUnfoldingMeasured(in.centrality));
    truth[s]=Copy(in.manager->GetHistogramJetPtOneDimensionalUnfoldingTruth(in.centrality));
    counts[s]=Copy(in.manager->GetHistogramJetPtOneDimensionalUnfoldingResponse(in.centrality));
    NoFlow(*measured[s]);NoFlow(*truth[s]);NoFlow(*counts[s]);SameAxis(*measured[s]->GetXaxis(),*counts[s]->GetXaxis());SameAxis(*truth[s]->GetXaxis(),*counts[s]->GetYaxis());
    Matrix(counts[s].get(),in,Form("jetPtResponse_split%d",s+1),"Reco jet p_{T} (GeV)","Gen jet p_{T} (GeV)","Matched response, conditional on reconstructed pT; all stored bins",true,true);
  }
  SameAxis(*measured[0]->GetXaxis(),*measured[1]->GetXaxis());SameAxis(*truth[0]->GetXaxis(),*truth[1]->GetXaxis());
  for(int split=0;split<2;++split){try{
    int train=split,held=1-split;double alpha=split?exposureBtoA:exposureAtoB;Require(std::isfinite(alpha)&&alpha>0,"Missing fixed exposure");
    auto& tm=*measured[train];auto& tt=*truth[train];auto& matrix=*counts[train];auto& hm=*measured[held];auto& ht=*truth[held];const int n=tm.GetNbinsX();
    for(auto* h:{&tm,&tt,&hm,&ht})for(int j=1;j<=n;++j){double w=h->GetBinContent(j),v=h->GetBinError(j);Require(std::isfinite(w)&&std::isfinite(v)&&w>=0,"Nonfinite or signed Bayes input");Require(w>0 || v==0,"Zero-content bin with nonzero variance");}
    for(int j=1;j<=n;++j){double matched=0;for(int i=1;i<=n;++i)matched+=matrix.GetBinContent(i,j);Require(std::isfinite(matched)&&matched>=0,"Invalid truth response marginal");Require(matched<=tt.GetBinContent(j)+5e-6*std::max(1.,tt.GetBinContent(j)),"Response exceeds truth marginal");Require(!(ht.GetBinContent(j)>0 && (tt.GetBinContent(j)<=0 || matched<=0)),Form("Held-out truth bin %d lacks positive training efficiency",j));}
    auto fake=Copy(&tm);fake->Reset();
    for(int i=1;i<=n;++i){Require(!(hm.GetBinContent(i)>0 && tm.GetBinContent(i)<=0),"Held-out measured bin lacks training support");double matched=0;
      for(int j=1;j<=n;++j){Require(matrix.GetBinContent(i,j)>=0,"Signed response unsupported by Bayes diagnostic");matched+=matrix.GetBinContent(i,j);}
      double f=tm.GetBinContent(i)-matched;Require(f>=-5e-6*std::max(1.,tm.GetBinContent(i)),"Response exceeds measured marginal");fake->SetBinContent(i,std::max(0.,f));}
    RooUnfoldResponse response(&tm,&tt,&matrix);
    std::string stem=std::string(output)+Form("/jetPt_split%d",split+1);TFile numerical((stem+"_scan.root").c_str(),"RECREATE");
    TNamed("definition","Independent A-to-B/B-to-A RooUnfoldBayes, all 11 native jet bins. Covariance uses held-out jet Sumw2, not full event covariance. No iteration is frozen.").Write();
    TNamed("refold_definition","FIXED_EXPOSURE_DIAGNOSTIC: Ntrain(i,j)/Ttrain(j) * unfolded(j) + alpha * train_fakes(i). Alpha is recorded raw-event exposure ratio, global for activity slices. Not asserted identical to RooUnfold internal fake handling; response/fake/exposure uncertainty omitted.").Write();
    tm.Write("train_measured");tt.Write("train_truth");matrix.Write("train_response");fake->Write("train_fake");hm.Write("heldout_measured");ht.Write("heldout_truth");
    TMatrixD vm(n,n);for(int i=0;i<n;++i)vm(i,i)=std::pow(hm.GetBinError(i+1),2);vm.Write("measured_covariance_sumw2");
    std::vector<std::unique_ptr<TH1D>> unfolded,refolded;
    for(int iteration=1;iteration<=20;++iteration){RooUnfoldBayes solver(&response,&hm,iteration);solver.SetVerbose(0);solver.SetMeasuredCov(vm);
      auto u=Copy(dynamic_cast<TH1D*>(solver.Hunfold(RooUnfolding::kCovariance)));TMatrixD vu=solver.Eunfold(RooUnfolding::kCovariance);auto f=Copy(&hm);f->Reset();
      for(int i=1;i<=n;++i){double value=alpha*fake->GetBinContent(i),variance=0;
        for(int j=1;j<=n;++j){double kij=tt.GetBinContent(j)>0?matrix.GetBinContent(i,j)/tt.GetBinContent(j):0;value+=kij*u->GetBinContent(j);
          for(int k=1;k<=n;++k){double kik=tt.GetBinContent(k)>0?matrix.GetBinContent(i,k)/tt.GetBinContent(k):0;variance+=kij*vu(j-1,k-1)*kik;}}
        Require(std::isfinite(value)&&variance>=-1e-8,"Invalid refold");f->SetBinContent(i,value);f->SetBinError(i,std::sqrt(std::max(0.,variance)));}
      numerical.cd();u->Write(Form("unfolded_k%d",iteration));vu.Write(Form("unfolded_cov_k%d",iteration));f->Write(Form("refolded_k%d",iteration));unfolded.push_back(std::move(u));refolded.push_back(std::move(f));
    }
    numerical.Close();std::vector<TH1D*> ucurves{&hm},fcurves;std::vector<std::string> ulab{"Held-out reconstructed jets"},flab;
    for(int k:{2,4,6,8,10}){ucurves.push_back(unfolded[k-1].get());fcurves.push_back(refolded[k-1].get());ulab.push_back(Form("Unfolded, %d iterations",k));flab.push_back(Form("Refolded, %d iterations",k));}
    Compare(ht,ucurves,ulab,stem+"_unfolded",a.selection.Data(),Form("Split %d; all 11 stored bins",split+1),"Jet p_{T} (GeV)","dN^{jet}/dp_{T} (GeV^{-1})","Ratio to truth");
    Compare(hm,fcurves,flab,stem+"_refolded",a.selection.Data(),Form("Split %d; fixed global event exposure %.6g",split+1,alpha),"Jet p_{T} (GeV)","dN^{jet}/dp_{T} (GeV^{-1})","Ratio to measured");
    status<<split+1<<",SCAN_EXECUTED_DIAGNOSTIC_ONLY,20 iterations; fixed-exposure refold\n";
  }catch(const std::exception& error){status<<split+1<<",BLOCKED,"<<error.what()<<'\n';std::cerr<<"JET_PT_CLOSURE_BLOCKED split="<<split+1<<' '<<error.what()<<'\n';}}
}
