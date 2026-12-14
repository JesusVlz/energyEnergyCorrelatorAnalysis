#include "drawJussiPPResponse.C"

// Same JDrawer presentation as the pp adapter; no fits are performed.
namespace JussiOOResponse {
using JussiPPResponse::Require;
using JussiPPResponse::GraphState;
using JussiPPResponse::SameHistogram;
void Panel(TH1D& values,const std::string& file,bool sigma,int low,int high) {
  auto* drawer=new JDrawer();drawer->SetCanvasSize(700,700);
  // User-requested frame40--500; the measured native bins remain50--500.
  TH1D frame(sigma?"OO_sigma_frame":"OO_mu_frame","",46,40,500);
  frame.SetDirectory(nullptr);frame.SetStats(false);
  frame.GetYaxis()->SetRangeUser(sigma?0.:.9,sigma?.34:1.1);
  drawer->DrawHistogram(&frame,"Gen p_{T} (GeV)",
    sigma?"#sigma(reco p_{T} / gen p_{T})":"#mu(reco p_{T} / gen p_{T})"," ","AXIS");
  values.SetLineColor(kBlack);values.GetXaxis()->SetRange(1,45);values.Draw("SAME");
  TLegend legend(.51,.65,.93,.92);
  legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.04);legend.SetTextFont(62);
  legend.SetHeader(Form("Inclusive jet, %d-%d%%",low,high));
  legend.AddEntry(&values,"All jets","l");legend.Draw();
  TLatex label;label.SetNDC();label.SetTextFont(62);label.SetTextSize(.04);label.SetTextAlign(31);
  label.DrawLatex(.93,.60,"PYTHIA+HIJING OO 5.36 TeV");
  TLine unity(40,1,500,1);unity.SetLineStyle(2);unity.SetLineColor(kBlack);unity.Draw("same");
  gPad->Modified();gPad->Update();gPad->GetCanvas()->SaveAs(file.c_str());
}
}
void drawJussiOOResponse(const char* fitFile,const char* projectedFile,
                        const char* outputDirectory,const char* panelDirectory) {
  using namespace JussiOOResponse;
  gROOT->SetBatch(true);TH1::AddDirectory(false);TStyle previous(*gStyle);
  std::unique_ptr<TFile> saved(TFile::Open(fitFile,"READ")),projected(TFile::Open(projectedFile,"READ"));
  Require(saved&&!saved->IsZombie()&&projected&&!projected->IsZombie(),"Unreadable OO input");
  const std::string out=outputDirectory,panels=panelDirectory;
  Require(gSystem->AccessPathName((out+"/numerical.root").c_str()),"Refusing numerical overwrite");
  std::unique_ptr<TFile> numerical(TFile::Open((out+"/numerical.root").c_str(),"CREATE"));
  Require(numerical&&!numerical->IsZombie(),"Cannot create numerical output");
  numerical->cd();
  TNamed("style_source","constructJetPtClosures.C::drawClosureHistogram; same pp Jussi adapter").Write();
  TNamed("definition","Matched corrected reco/gen response, Gaussian mu and sigma (not sigma/mu), existing fit errors unchanged. Source reco selection>=40GeV. No refits.").Write();
  TNamed("display_range","Requested gen-axis40--500GeV; all45native gen bins50--500 are shown.40--50 has no native stored slice and remains blank, without invented values or bins. The former120GeV display restriction is removed.").Write();
  TNamed("display_label_correction","Owner-confirmed OO simulation display: PYTHIA+HIJING OO5.36TeV. Source metadata, object keys and provenance remain unchanged.").Write();
  std::ofstream csv(out+"/fit_points.csv");csv<<std::setprecision(17);
  csv<<"channel,centrality_low,centrality_high,quantity,bin,gen_pt_low,gen_pt_high,value,error,displayed\n";
  const int lows[]={0,30,50},highs[]={30,50,90};
  for(int c=0;c<3;++c){
    const std::string channel="OO_C"+std::to_string(lows[c])+"_"+std::to_string(highs[c]);
    auto* dir=numerical->mkdir(channel.c_str());
    for(int bin=0;bin<45;++bin){
      auto* a=dynamic_cast<TH1D*>(saved->Get((channel+"/source_distributions/pt_"+std::to_string(bin)).c_str()));
      auto* b=dynamic_cast<TH1D*>(projected->Get(("jetPtClosure_inclusiveJet/jetPtClosure_inclusiveJet_C"+std::to_string(c+1)+"T"+std::to_string(bin)).c_str()));
      Require(a&&b,"Missing native OO matched-reco/gen distribution");SameHistogram(*a,*b);
    }
    for(int kind=0;kind<2;++kind){
      const bool sigma=kind==1;const std::string quantity=sigma?"sigma":"mu";
      auto* graph=dynamic_cast<TGraphErrors*>(saved->Get((channel+"/"+channel+"_"+quantity+"_pt").c_str()));
      Require(graph&&graph->GetN()==45,"Expected45saved native OO fit points");
      const auto before=GraphState(*graph);
      TH1D values((quantity+"_native_fit_summary").c_str(),"",45,50,500);values.SetDirectory(nullptr);
      for(int i=0;i<45;++i){
        Require(graph->GetPointX(i)==55.+10*i&&graph->GetErrorX(i)==5.,"Native coordinate/bin mismatch");
        const double y=graph->GetPointY(i),error=graph->GetErrorY(i);
        Require(y-error>=(sigma?0.:.9)&&y+error<=(sigma?.34:1.1),"Fixed Jussi axes would clip a value/error");
        values.SetBinContent(i+1,y);values.SetBinError(i+1,error);
        csv<<channel<<','<<lows[c]<<','<<highs[c]<<','<<quantity<<','<<i+1<<','<<50.+10*i<<','<<60.+10*i<<','<<y<<','<<error<<",1\n";
      }
      Panel(values,panels+"/"+channel+"_"+quantity+".pdf",sigma,lows[c],highs[c]);
      dir->cd();values.Write();graph->Write((quantity+"_original_graph").c_str());
      Require(GraphState(*graph)==before,"Drawing changed the original graph");
      for(int i=0;i<45;++i)Require(values.GetBinContent(i+1)==graph->GetPointY(i)
        &&values.GetBinError(i+1)==graph->GetErrorY(i),"Histogram representation changed fit values/errors");
    }
  }
  numerical->Write();numerical->Close();previous.Copy(*gStyle);
  std::cout<<"JUSSI_OO_PDF_ONLY_PASS NO_REFITS AXIS40_500 NATIVE50_500 THREE_CENTRALITIES\n";
}

