#include "../JDrawer.h"
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TNamed.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Summaries of saved projections only; no analyzer or production macro runs.
namespace JetL2Response {
constexpr double fitLow=.5,fitHigh=1.5;
const char* ooSplit="projected/OOMC/partial/OO_MC_split_jetResponse_matchedJets/projections/raw/response_processed.root";
const char* ooIntegrated="projected/OOMC/partial/OO_MC_integrated_jetResponse_matchedJets/projections/raw/response_processed.root";
const char* pp="projected/ppMC/partial/ppRef_MC_inclusive_jetResponse_matchedJets/projections/raw/qa_processed.root";
void Require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
struct Channel {
  std::string name,label,path;int centrality;double recoMin;bool isOO;
  std::unique_ptr<TGraphErrors> muPt,sigmaPt,muEta,sigmaEta;
};
std::vector<double> State(const TH1& h) {
  std::vector<double> state={double(h.GetNbinsX()),h.GetEntries(),double(h.GetSumw2N())};
  for(int b=1;b<=h.GetNbinsX()+1;++b)state.push_back(h.GetXaxis()->GetBinLowEdge(b));
  for(int b=0;b<h.GetNcells();++b) {
    state.push_back(h.GetBinContent(b));state.push_back(h.GetBinError(b));
    if(h.GetSumw2N())state.push_back(h.GetSumw2()->At(b));
  }
  return state;
}
std::unique_ptr<TGraphErrors> Graph(const std::string& name) {
  auto g=std::make_unique<TGraphErrors>();g->SetName(name.c_str());g->SetTitle("");
  g->SetLineColor(TColor::GetColor("#0072B2"));g->SetMarkerColor(g->GetLineColor());
  g->SetMarkerStyle(20);g->SetMarkerSize(.65);g->SetLineWidth(1);return g;
}
void Extract(Channel& ch,TFile& numerical,std::ofstream& fits,std::ofstream& bins,
             std::ofstream& audit,int& accepted,int& rejected) {
  std::unique_ptr<TFile> input(TFile::Open(ch.path.c_str(),"READ"));
  Require(input&&!input->IsZombie(),"Cannot open "+ch.path);
  auto* saved=numerical.mkdir(ch.name.c_str());saved->cd();
  TNamed("source",ch.path.c_str()).Write();
  TNamed("stage","After L2Relative only; raw matched response is not stored").Write();
  TNamed("eta_definition","Reconstructed analysis-jet eta, WTA axis; not generated eta").Write();
  TNamed("fit_definition","Gaussian chi-square fit using stored weighted-bin errors, 0.5 <= reco/gen <= 1.5; ROOT QSN0R. mu/sigma are fit parameters, not moments or sigma/mu. Marginal fit errors are not full event covariance.").Write();
  auto* raw=saved->mkdir("source_distributions");auto* results=saved->mkdir("fit_results");
  ch.muPt=Graph(ch.name+"_mu_pt");ch.sigmaPt=Graph(ch.name+"_sigma_pt");
  ch.muEta=Graph(ch.name+"_mu_eta");ch.sigmaEta=Graph(ch.name+"_sigma_eta");
  for(int coordinate=0;coordinate<2;++coordinate)for(int i=0;i<(coordinate==0?45:50);++i) {
    const double low=coordinate==0?50.+10.*i:-2.5+.1*i;
    const double high=low+(coordinate==0?10.:.1);
    const std::string key="jetPtClosure_inclusiveJet/jetPtClosure_inclusiveJet_C"+
      std::to_string(ch.centrality)+(coordinate==0?"T":"E")+std::to_string(i);
    auto* source=dynamic_cast<TH1D*>(input->Get(key.c_str()));
    Require(source,"Missing saved projection "+ch.path+":"+key);
    const auto initial=State(*source);
    const std::string name=(coordinate==0?"pt_":"eta_")+std::to_string(i);
    std::unique_ptr<TH1D> h(static_cast<TH1D*>(source->Clone(name.c_str())));
    h->SetDirectory(nullptr);Require(initial==State(*h),"Clone changed source payload");
    int errorBins=0,negativeBins=0;double sumw=0,sumw2=0;
    for(int b=0;b<=h->GetNbinsX()+1;++b) {
      const double y=h->GetBinContent(b),error=h->GetBinError(b);
      Require(std::isfinite(y)&&std::isfinite(error),"Nonfinite response input");
      bins<<ch.name<<','<<(coordinate==0?"pt":"eta")<<','<<i<<','<<b<<','
        <<h->GetXaxis()->GetBinLowEdge(b)<<','<<h->GetXaxis()->GetBinUpEdge(b)<<','
        <<y<<','<<error<<','<<(b==0||b==h->GetNbinsX()+1?"FLOW":"REGULAR")<<'\n';
      if(b>=1&&b<=h->GetNbinsX()&&h->GetBinCenter(b)>=fitLow&&h->GetBinCenter(b)<=fitHigh) {
        if(error>0)++errorBins;if(y<0)++negativeBins;sumw+=y;sumw2+=error*error;
      }
    }
    double mu=std::numeric_limits<double>::quiet_NaN(),sigma=mu,muError=mu,sigmaError=mu,chi2=mu;
    int status=-1,covariance=-1,ndf=0;std::string reason="EMPTY_FIT_WINDOW";
    if(sumw>0&&errorBins>3&&negativeBins==0) {
      TF1 gaussian((ch.name+"_fit_"+std::to_string(coordinate)+"_"+std::to_string(i)).c_str(),"gaus",fitLow,fitHigh);
      auto result=h->Fit(&gaussian,"QSN0R","",fitLow,fitHigh);status=int(result);
      if(result.Get()) {
        covariance=result->CovMatrixStatus();ndf=result->Ndf();chi2=result->Chi2();
        mu=result->Parameter(1);sigma=result->Parameter(2);muError=result->ParError(1);sigmaError=result->ParError(2);
        results->cd();result->Write(h->GetName());
      }
      reason=status!=0?"FIT_FAILED":(covariance!=3?"COVARIANCE_NOT_ACCURATE":
        (ndf<=0?"NONPOSITIVE_NDF":(!std::isfinite(mu)||!std::isfinite(sigma)||
         !std::isfinite(muError)||!std::isfinite(sigmaError)||sigma<=0||muError<=0||sigmaError<=0?
         "INVALID_PARAMETERS":"VALID")));
    } else if(negativeBins)reason="SIGNED_FIT_INPUT";
    else if(sumw>0)reason="INSUFFICIENT_ERROR_BINS";
    fits<<ch.name<<",after_L2Relative,"<<(coordinate==0?"gen_pt":"reco_WTA_eta")<<','<<i<<','<<low<<','<<high
      <<','<<mu<<','<<muError<<','<<sigma<<','<<sigmaError<<','<<status<<','<<covariance<<','<<chi2<<','<<ndf
      <<','<<errorBins<<','<<(sumw2>0?sumw*sumw/sumw2:0.)<<','<<sumw<<','<<sumw2<<','<<h->GetEntries()
      <<','<<h->GetBinContent(0)<<','<<h->GetBinContent(h->GetNbinsX()+1)<<','<<reason<<','<<ch.path<<','<<key<<'\n';
    if(reason=="VALID") {
      auto& mg=coordinate==0?ch.muPt:ch.muEta;auto& sg=coordinate==0?ch.sigmaPt:ch.sigmaEta;
      const int point=mg->GetN();mg->SetPoint(point,.5*(low+high),mu);mg->SetPointError(point,.5*(high-low),muError);
      sg->SetPoint(point,.5*(low+high),sigma);sg->SetPointError(point,.5*(high-low),sigmaError);++accepted;
    } else ++rejected;
    Require(initial==State(*h)&&initial==State(*source),"Fit changed source payload");
    raw->cd();h->Write();auto* stored=dynamic_cast<TH1D*>(raw->Get(h->GetName()));
    Require(stored&&initial==State(*stored),"ROOT roundtrip changed source payload");
    audit<<ch.name<<','<<(coordinate==0?"pt":"eta")<<','<<i<<",PASS,PASS,PASS,"<<h->GetNcells()<<'\n';
  }
  saved->cd();for(auto* g:{ch.muPt.get(),ch.sigmaPt.get(),ch.muEta.get(),ch.sigmaEta.get()})g->Write();
}
void Text(double x,double y,const std::string& value,double size=23,bool bold=false) {
  TLatex text;text.SetNDC();text.SetTextFont(bold?63:43);text.SetTextSize(size);text.DrawLatex(x,y,value.c_str());
}
void Panel(TPad& pad,const Channel& ch,const TGraphErrors& graph,bool isPt,bool sigma,int index) {
  pad.SetFillColor(kWhite);pad.SetLeftMargin(.20);pad.SetRightMargin(.055);
  pad.SetTopMargin(.14);pad.SetBottomMargin(.20);pad.SetTicks(1,1);pad.Draw();pad.cd();
  double minimum=sigma?0.:.9,maximum=sigma?.3:1.1;
  for(int p=0;p<graph.GetN();++p) {
    minimum=std::min(minimum,graph.GetPointY(p)-graph.GetErrorY(p));
    maximum=std::max(maximum,graph.GetPointY(p)+graph.GetErrorY(p));
  }
  const double padding=.12*(maximum-minimum);minimum=sigma&&minimum>=0?0:minimum-padding;maximum+=padding;
  TH1D frame((ch.name+"_frame_"+std::to_string(index)).c_str(),"",1,isPt?50.:-1.6,isPt?500.:1.6);
  frame.SetDirectory(nullptr);frame.SetStats(false);frame.SetMinimum(minimum);frame.SetMaximum(maximum);
  JDrawer drawer;drawer.SetFont(43);drawer.SetTitleSizeX(24);drawer.SetTitleSizeY(24);
  drawer.SetLabelSizeX(21);drawer.SetLabelSizeY(21);drawer.SetTitleOffsetX(1.3);drawer.SetTitleOffsetY(1.65);
  drawer.DrawHistogramToCurrentCanvas(&frame,isPt?"Gen jet p_{T} (GeV)":"Reco jet #eta (WTA)",
    sigma?"#sigma(p_{T}^{reco}/p_{T}^{gen})":"#mu(p_{T}^{reco}/p_{T}^{gen})","","AXIS");
  frame.GetYaxis()->SetNdivisions(505);frame.GetXaxis()->SetNdivisions(isPt?505:508);frame.DrawCopy("AXIS");
  if(!sigma){TLine line(isPt?50.:-1.6,1,isPt?500.:1.6,1);line.SetLineColor(kGray+1);line.SetLineStyle(2);line.DrawClone();}
  graph.DrawClone("P SAME");Text(.20,.91,sigma?"Gaussian width":"Gaussian mean",23,true);pad.RedrawAxis();
}
void Draw(const Channel& ch,const std::string& out,TFile& numerical) {
  TCanvas canvas(ch.name.c_str(),"L2Relative matched jet response",1200,1060);canvas.SetCanvasSize(1200,1060);canvas.SetFillColor(kWhite);
  Text(.035,.963,"CMS Simulation",29,true);Text(.66,.963,"Work in progress",25);
  Text(.035,.922,ch.isOO?"OO, #sqrt{s_{NN}} = 5.36 TeV; PYTHIA+HIJING":"pp, #sqrt{s} = 5.36 TeV; PYTHIA",26);
  Text(.035,.883,ch.label+"; R = 0.4 PF jets, WTA axis; |#eta_{reco}| < 1.6",23);
  Text(.035,.846,Form("After L2Relative; selected p_{T}^{reco} #geq %.0f GeV; saved partial sample",ch.recoMin),23);
  TPad p1((ch.name+"_p1").c_str(),"",0,.425,.5,.825),p2((ch.name+"_p2").c_str(),"",.5,.425,1,.825);
  TPad p3((ch.name+"_p3").c_str(),"",0,.055,.5,.425),p4((ch.name+"_p4").c_str(),"",.5,.055,1,.425);
  canvas.cd();Panel(p1,ch,*ch.muPt,true,false,0);canvas.cd();Panel(p2,ch,*ch.sigmaPt,true,true,1);
  canvas.cd();Panel(p3,ch,*ch.muEta,false,false,2);canvas.cd();Panel(p4,ch,*ch.sigmaEta,false,true,3);
  canvas.cd();Text(.035,.025,"Gaussian fit: 0.5 < reco/gen < 1.5. Before L2Relative: matched response not stored.",21);
  canvas.Modified();canvas.Update();const std::string stem=out+"/"+ch.name+"_after_L2Relative";
  Require(gSystem->AccessPathName((stem+".pdf").c_str()),"Refusing figure overwrite");canvas.SaveAs((stem+".pdf").c_str());
  numerical.GetDirectory(ch.name.c_str())->cd();canvas.Write("canvas");
}
}
void plotJetL2Response(const char* outputDirectory) {
  using namespace JetL2Response;gROOT->SetBatch(true);TH1::AddDirectory(false);TStyle savedStyle(*gStyle);
  const std::string out=outputDirectory;Require(!gSystem->AccessPathName(out.c_str()),"Output directory must be prepared by run.py");
  Require(gSystem->AccessPathName((out+"/numerical.root").c_str()),"Refusing numerical overwrite");
  std::unique_ptr<TFile> numerical(TFile::Open((out+"/numerical.root").c_str(),"CREATE"));
  Require(numerical&&!numerical->IsZombie(),"Cannot create numerical output");
  std::ofstream fits(out+"/fits.csv"),bins(out+"/source_bins.csv"),audit(out+"/invariance.csv");
  fits<<std::setprecision(17);bins<<std::setprecision(17);
  fits<<"channel,stage,coordinate,bin,low,high,mu,mu_error,sigma,sigma_error,fit_status,covariance_status,chi2,ndf,error_bins,fit_window_neff,fit_window_sumw,fit_window_sumw2,source_entries,underflow,overflow,status,source_file,source_object\n";
  bins<<"channel,coordinate,coordinate_bin,response_bin,low,high,content,error,bin_type\n";
  audit<<"channel,coordinate,bin,clone,after_fit,ROOT_roundtrip,cells\n";
  std::vector<Channel> channels;
  channels.push_back({"OO_C0_30","Centrality 0#minus30%",ooSplit,1,40,true});
  channels.push_back({"OO_C30_50","Centrality 30#minus50%",ooSplit,2,40,true});
  channels.push_back({"OO_C50_90","Centrality 50#minus90%",ooSplit,3,40,true});
  channels.push_back({"OO_C90_100","Centrality 90#minus100%",ooSplit,4,40,true});
  channels.push_back({"OO_integrated_0_100","Centrality integrated 0#minus100%",ooIntegrated,0,40,true});
  channels.push_back({"pp_inclusive","Inclusive pp",pp,0,10,false});
  int accepted=0,rejected=0;
  for(auto& channel:channels){Extract(channel,*numerical,fits,bins,audit,accepted,rejected);Draw(channel,out,*numerical);
    std::cout<<"FINISHED "<<channel.name<<" pt="<<channel.muPt->GetN()<<" eta="<<channel.muEta->GetN()<<'\n';}
  numerical->Write();numerical->Close();savedStyle.Copy(*gStyle);
  std::cout<<"SOURCE_INVARIANCE_PASS 570 distributions; accepted="<<accepted<<" unavailable="<<rejected<<'\n';
}

