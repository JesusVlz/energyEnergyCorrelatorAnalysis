#include "../JDrawer.h"
#include <TFile.h>
#include <TGraphErrors.h>
#include <THnSparse.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TNamed.h>
#include <TSystem.h>
#include <fstream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace JussiPPResponse {
void Require(bool ok,const std::string& why){if(!ok)throw std::runtime_error(why);}
std::vector<double> GraphState(const TGraphErrors& g){
  std::vector<double> v;
  for(int i=0;i<g.GetN();++i)for(double x:{g.GetPointX(i),g.GetPointY(i),g.GetErrorX(i),g.GetErrorY(i)})v.push_back(x);
  return v;
}
void SameHistogram(const TH1& a,const TH1& b){
  Require(a.GetNbinsX()==b.GetNbinsX(),"Different response binning");
  for(int i=0;i<=a.GetNbinsX()+1;++i)
    Require(a.GetBinContent(i)==b.GetBinContent(i)&&a.GetBinError(i)==b.GetBinError(i),"Saved source revision mismatch");
}
void Panel(TH1D& values,const std::string& panelFile,bool sigma) {
  // These are drawClosureHistogram's unmodified style choices.
  auto* drawer=new JDrawer();drawer->SetCanvasSize(700,700);
  TH1D frame(sigma?"sigma_frame":"mu_frame","",45,50,500);
  frame.SetDirectory(nullptr);frame.SetStats(false);
  frame.GetYaxis()->SetRangeUser(sigma?0.:.9,sigma?.34:1.1);
  drawer->DrawHistogram(&frame,"Gen p_{T} (GeV)",
      sigma?"#sigma(reco p_{T} / gen p_{T})":"#mu(reco p_{T} / gen p_{T})"," ","AXIS");
  // Preserve all 45 native numerical bins, but draw only Jussi's bins 8--45.
  // The lower bins remain absent from the display, rather than zero-valued.
  values.SetLineColor(kBlack);values.GetXaxis()->SetRange(8,45);
  values.Draw("SAME");
  TLegend legend(.51,.65,.93,.92);
  legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.04);legend.SetTextFont(62);
  legend.SetHeader("Inclusive jet, pp");legend.AddEntry(&values,"All jets","l");legend.Draw();
  TLatex label;label.SetNDC();label.SetTextFont(62);label.SetTextSize(.04);
  label.DrawLatex(.51,.60,"Pythia pp 5.36 TeV");
  TLine unity(50,1,500,1);unity.SetLineStyle(2);unity.SetLineColor(kBlack);unity.Draw("same");
  gPad->Modified();gPad->Update();gPad->GetCanvas()->SaveAs(panelFile.c_str());
  // Follow the legacy macro's canvas/drawer lifetime; ROOT exits after export.
}
}
void drawJussiPPResponse(const char* fitFile,const char* rawFile,const char* projectedFile,
                         const char* outputDirectory,const char* panelDirectory) {
  using namespace JussiPPResponse;
  gROOT->SetBatch(true);TH1::AddDirectory(false);TStyle previous(*gStyle);
  std::unique_ptr<TFile> saved(TFile::Open(fitFile,"READ")),raw(TFile::Open(rawFile,"READ")),
      projected(TFile::Open(projectedFile,"READ"));
  Require(saved&&!saved->IsZombie()&&raw&&!raw->IsZombie()&&projected&&!projected->IsZombie(),"Unreadable input");
  auto* sparse=dynamic_cast<THnSparse*>(raw->Get("jetPtClosure"));
  Require(sparse&&sparse->GetNdimensions()==7&&sparse->GetCalculateErrors(),"Need matched sparse with real Sumw2");
  for(int axis:{0,1})
    Require(sparse->GetAxis(axis)->GetNbins()==45&&sparse->GetAxis(axis)->GetXmin()==50
            &&sparse->GetAxis(axis)->GetXmax()==500,"Native closure axes changed");
  std::unique_ptr<THnSparse> check(static_cast<THnSparse*>(sparse->Clone("selection_audit_sparse")));
  check->GetAxis(0)->SetRange(8,45);
  std::unique_ptr<TH1D> reco(check->Projection(1,"E"));reco->SetDirectory(nullptr);
  Require(reco->GetSumw2N()>0&&reco->GetBinContent(0)==0&&reco->GetBinError(0)==0
          &&reco->GetSumw2()->At(0)==0,"Reco>=40 cannot be certified from this source");
  for(int bin=7;bin<45;++bin){
    auto* a=dynamic_cast<TH1D*>(saved->Get(("pp_inclusive/source_distributions/pt_"+std::to_string(bin)).c_str()));
    auto* b=dynamic_cast<TH1D*>(projected->Get(("jetPtClosure_inclusiveJet/jetPtClosure_inclusiveJet_C0T"+std::to_string(bin)).c_str()));
    Require(a&&b,"Missing native matched-reco/gen distribution");SameHistogram(*a,*b);
  }
  const std::string out=outputDirectory,panels=panelDirectory;
  Require(gSystem->AccessPathName((out+"/numerical.root").c_str()),"Refusing numerical overwrite");
  std::unique_ptr<TFile> numerical(TFile::Open((out+"/numerical.root").c_str(),"CREATE"));
  Require(numerical&&!numerical->IsZombie(),"Cannot create numerical output");
  numerical->cd();
  TNamed("style_source","plotting/constructJetPtClosures.C::drawClosureHistogram and JDrawer defaults").Write();
  TNamed("selection","Requested reco pT>=40 GeV; source base cut is 10 GeV. Within the displayed gen120--500 GeV bins, native reco underflow below50 GeV has exactly zero sumw and sumw2, so the requested40 GeV cut is redundant. This statement does not apply to eta-integrated or lower-gen-pT plots.").Write();
  TNamed("definition","Matched corrected reco pT/gen pT; saved Gaussian mu and sigma, not sigma/mu. No refits. Black Jussi style; original10GeV bins, originalmean0.9--1.1 andwidth0--0.34 axes.").Write();
  reco->Write("reco_projection_for_gen120_500");
  std::ofstream csv(out+"/fit_points.csv");csv<<std::setprecision(17);
  csv<<"quantity,bin,gen_pt_low,gen_pt_high,value,error,displayed\n";
  for(int kind=0;kind<2;++kind){
    const bool sigma=kind==1;const std::string quantity=sigma?"sigma":"mu";
    const std::string key="pp_inclusive/pp_inclusive_"+quantity+"_pt";
    auto* graph=dynamic_cast<TGraphErrors*>(saved->Get(key.c_str()));
    Require(graph&&graph->GetN()==45,"Need the45native saved fit points");
    const auto before=GraphState(*graph);
    TH1D values((quantity+"_native_fit_summary").c_str(),"",45,50,500);values.SetDirectory(nullptr);
    for(int i=0;i<45;++i){
      Require(graph->GetPointX(i)==55.+10*i&&graph->GetErrorX(i)==5.,"Coordinate/bin mismatch");
      const double y=graph->GetPointY(i),e=graph->GetErrorY(i);
      values.SetBinContent(i+1,y);values.SetBinError(i+1,e);
      if(i>=7)Require(y-e>=(sigma?0.:.9)&&y+e<=(sigma?.34:1.1),"Fixed Jussi range would clip data/error");
      csv<<quantity<<','<<i+1<<','<<50.+10*i<<','<<60.+10*i<<','<<y<<','<<e<<','<<(i>=7?1:0)<<'\n';
    }
    Panel(values,panels+"/"+quantity+".pdf",sigma);
    numerical->cd();values.Write();graph->Write((quantity+"_original_graph").c_str());
    Require(GraphState(*graph)==before,"Source graph changed during drawing");
    for(int i=0;i<45;++i)Require(values.GetBinContent(i+1)==graph->GetPointY(i)
        &&values.GetBinError(i+1)==graph->GetErrorY(i),"Histogram conversion changed fit values/errors");
  }
  numerical->Write();numerical->Close();previous.Copy(*gStyle);
  std::cout<<"JUSSI_PP_PDF_ONLY_PASS NO_REFITS DISPLAYED_GEN120_500 RECO40_REDUNDANT\n";
}

