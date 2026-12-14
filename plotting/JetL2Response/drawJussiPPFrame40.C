#include "drawJussiPPResponse.C"

// Display-frame adapter only: retain the already verified pp points and fits.
namespace JussiPPFrame40 {
void Panel(TH1D& values,const std::string& file,bool sigma) {
  auto* drawer=new JDrawer();drawer->SetCanvasSize(700,700);
  TH1D frame(sigma?"pp_sigma_frame40":"pp_mu_frame40","",46,40,500);
  frame.SetDirectory(nullptr);frame.SetStats(false);
  frame.GetYaxis()->SetRangeUser(sigma?0.:.9,sigma?.34:1.1);
  drawer->DrawHistogram(&frame,"Gen p_{T} (GeV)",
    sigma?"#sigma(reco p_{T} / gen p_{T})":"#mu(reco p_{T} / gen p_{T})"," ","AXIS");
  values.SetLineColor(kBlack);values.GetXaxis()->SetRange(8,45);values.Draw("SAME");
  TLegend legend(.51,.65,.93,.92);
  legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.04);legend.SetTextFont(62);
  legend.SetHeader("Inclusive jet, pp");legend.AddEntry(&values,"All jets","l");legend.Draw();
  TLatex label;label.SetNDC();label.SetTextFont(62);label.SetTextSize(.04);
  label.DrawLatex(.51,.60,"Pythia pp 5.36 TeV");
  TLine unity(40,1,500,1);unity.SetLineStyle(2);unity.SetLineColor(kBlack);unity.Draw("same");
  gPad->Modified();gPad->Update();gPad->GetCanvas()->SaveAs(file.c_str());
}
}
void drawJussiPPFrame40(const char* inputFile,const char* outputDirectory,const char* panelDirectory) {
  using namespace JussiPPResponse;
  gROOT->SetBatch(true);TH1::AddDirectory(false);TStyle previous(*gStyle);
  std::unique_ptr<TFile> saved(TFile::Open(inputFile,"READ"));
  Require(saved&&!saved->IsZombie(),"Cannot read saved pp summaries");
  const std::string out=outputDirectory,panels=panelDirectory;
  Require(gSystem->AccessPathName((out+"/numerical_pp.root").c_str()),"Refusing numerical overwrite");
  std::unique_ptr<TFile> numerical(TFile::Open((out+"/numerical_pp.root").c_str(),"CREATE"));
  Require(numerical&&!numerical->IsZombie(),"Cannot create numerical export");
  numerical->cd();
  TNamed("display_range","Frame40--500GeV; retained verified pp points gen120--500GeV only. No new fits or fabricated lower-bin points.").Write();
  TNamed("selection","Source base reco threshold10GeV. Existing audit establishes reco40GeV-cut equivalence for displayed gen120--500GeV only. No claim for lower bins.").Write();
  std::ofstream csv(out+"/pp_fit_points.csv");csv<<std::setprecision(17);
  csv<<"channel,quantity,bin,gen_pt_low,gen_pt_high,value,error,displayed\n";
  for(int kind=0;kind<2;++kind){
    const bool sigma=kind==1;const std::string quantity=sigma?"sigma":"mu";
    auto* original=dynamic_cast<TH1D*>(saved->Get((quantity+"_native_fit_summary").c_str()));
    auto* graph=dynamic_cast<TGraphErrors*>(saved->Get((quantity+"_original_graph").c_str()));
    Require(original&&graph&&original->GetNbinsX()==45&&graph->GetN()==45,"Missing saved native summaries");
    const auto before=GraphState(*graph);
    TH1D values(*original);values.SetDirectory(nullptr);
    for(int i=0;i<45;++i){
      Require(original->GetXaxis()->GetBinLowEdge(i+1)==50.+10*i
        &&original->GetXaxis()->GetBinUpEdge(i+1)==60.+10*i
        &&graph->GetPointX(i)==55.+10*i&&graph->GetErrorX(i)==5.,"Native bin mismatch");
      const double y=graph->GetPointY(i),error=graph->GetErrorY(i);
      Require(values.GetBinContent(i+1)==y&&values.GetBinError(i+1)==error,"Saved histogram/graph mismatch");
      if(i>=7)Require(y-error>=(sigma?0.:.9)&&y+error<=(sigma?.34:1.1),"Jussi axes clip data/error");
      csv<<"pp_inclusive,"<<quantity<<','<<i+1<<','<<50.+10*i<<','<<60.+10*i<<','<<y<<','<<error<<','<<(i>=7?1:0)<<'\n';
    }
    JussiPPFrame40::Panel(values,panels+"/pp_"+quantity+".pdf",sigma);
    SameHistogram(*original,values);Require(GraphState(*graph)==before,"Drawing changed source graph");
    numerical->cd();values.Write();graph->Write((quantity+"_original_graph").c_str());
  }
  numerical->Write();numerical->Close();previous.Copy(*gStyle);
  std::cout<<"PP_FRAME40_PASS 90_UNCHANGED_POINTS 76_DISPLAYED_POINTS NO_REFITS\n";
}
