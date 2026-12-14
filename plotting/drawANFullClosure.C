#include "JDrawer.h"
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <vector>

// Full corrected RecoReco MC signal / particle-level GenGen signal only.
// Input arithmetic/provenance is checked by produceANFullClosure.py.
// Presentation reuses the repository JDrawer and AN Figs211,212,216.
namespace ANFullClosure {
void Need(bool ok,const TString& why){if(!ok)throw std::runtime_error(why.Data());}
template<class T>T* Get(TDirectory* d,const TString& name){auto* p=dynamic_cast<T*>(d->Get(name));Need(p,"Missing "+name);return p;}
void Text(double x,double y,const TString& text,double size=.03,int font=42,int align=11){TLatex t;t.SetNDC();t.SetTextSize(size);t.SetTextFont(font);t.SetTextAlign(align);t.DrawLatex(x,y,text);}
JDrawer* Drawer(bool logY){static auto* d=new JDrawer();d->Reset();d->SetFont(42);d->SetLogX(true);d->SetLogY(logY);d->SetTickX(true);d->SetTickY(true);d->SetTitleSizeX(.065);d->SetTitleSizeY(.060);d->SetLabelSizeX(.051);d->SetLabelSizeY(.051);d->SetTitleOffsetY(1.42);d->SetNDivisionsY(505);return d;}
TPad* Pad(TCanvas& c,int column,bool upper,bool single=false){c.cd();double left=.01+column*.33;auto* p=new TPad(Form("p%d_%d",column,upper),"",left,single?.20:upper?.42:.16,left+.33,single?.85:upper?.85:.42);p->SetMargin(.18,.035,upper?.02:.23,.105);p->SetTicks(1,1);p->Draw();p->cd();return p;}
TH1D* Clone(TH1D* h){auto* x=dynamic_cast<TH1D*>(h->Clone());x->SetDirectory(nullptr);x->SetBit(kCanDelete);return x;}
int Iteration(TDirectory* d){std::string record=Get<TNamed>(d,"Record")->GetTitle();std::smatch found;Need(std::regex_search(record,found,std::regex("\\\"iteration\\\"\\s*:\\s*([0-9]+)")),"Missing iteration metadata");return std::stoi(found[1]);}
void Ratio(TDirectory* jet,TPad* pad,const char* name,double low,double high,bool single=false){auto* source=Get<TH1D>(jet,name);double min=.8,max=1.2;for(int i=1;i<=source->GetNbinsX();++i)if(source->GetBinCenter(i)>=low&&source->GetBinCenter(i)<=high){min=std::min(min,source->GetBinContent(i)-source->GetBinError(i)-.025);max=std::max(max,source->GetBinContent(i)+source->GetBinError(i)+.025);}auto* frame=new TH1D(Form("ratio_frame_%s",pad->GetName()),"",100,low,high);frame->SetDirectory(nullptr);frame->SetBit(kCanDelete);frame->SetMinimum(min);frame->SetMaximum(max);Drawer(false)->DrawHistogramToPad(frame,pad,"#Deltar",single?"(OO / pp)_{corr} / (OO / pp)_{truth}":"Corrected / truth","","AXIS");if(!single){frame->GetYaxis()->SetTitleSize(.084);frame->GetYaxis()->SetLabelSize(.074);frame->GetXaxis()->SetTitleSize(.087);frame->GetXaxis()->SetLabelSize(.076);frame->GetYaxis()->SetTitleOffset(.98);}TLine line(low,1,high,1);line.SetLineStyle(2);line.SetLineColor(kGray+2);line.DrawClone();auto* h=Clone(source);h->SetLineColor(kBlack);h->SetMarkerColor(kBlack);h->SetMarkerStyle(20);h->SetMarkerSize(.7);h->Draw("E1 SAME");pad->RedrawAxis();}
void Spectrum(TDirectory* jet,TPad* pad,int lowJet,double low,double high){auto* c=Get<TH1D>(jet,"corrected");auto* t=Get<TH1D>(jet,"truth");double min=1e100,max=0;for(auto* h:{c,t})for(int i=1;i<=h->GetNbinsX();++i)if(h->GetBinCenter(i)>=low&&h->GetBinCenter(i)<=high){min=std::min(min,h->GetBinContent(i));max=std::max(max,h->GetBinContent(i)+h->GetBinError(i));}Need(max>0,"Empty closure signal");bool log=min>0;auto* frame=new TH1D(Form("spectrum_frame_%s",pad->GetName()),"",100,low,high);frame->SetDirectory(nullptr);frame->SetBit(kCanDelete);frame->SetMinimum(log?min*.5:std::min(0.,min-.1*max));frame->SetMaximum(max*(log?3:1.4));Drawer(log)->DrawHistogramToPad(frame,pad,"","Normalized EEC","","AXIS");frame->GetXaxis()->SetLabelSize(0);auto* truth=Clone(t);truth->SetLineColor(kRed+1);truth->SetLineWidth(2);truth->Draw("HIST E SAME");auto* corrected=Clone(c);corrected->SetMarkerStyle(20);corrected->SetMarkerSize(.65);corrected->SetLineColor(kBlack);corrected->Draw("E1 SAME");Text(.20,.925,Form("%d < p_{T}^{jet} < %d GeV",lowJet,lowJet+40),.048,62);Text(.23,.79,Form("N_{iter} = %d",Iteration(jet)),.040);if(lowJet==40){TLegend legend(.22,.55,.91,.73);legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.037);legend.AddEntry(corrected,"Full corrected signal","lp");legend.AddEntry(truth,"Particle-level signal","l");legend.DrawClone();}pad->RedrawAxis();}
void Header(TCanvas& c,const TString& label,int power,double threshold,const TString& direction,bool doubleRatio){c.cd();Text(.032,.960,"CMS",.028,62);Text(.117,.960,"Work in progress",.021,52);Text(.966,.960,"5.36 TeV",.024,42,31);Text(.5,.916,Form("7F  |  %s  |  %s  |  n = %d  |  p_{T}^{trk} > %g GeV",doubleRatio?"OO/pp closure":"Full-analysis MC closure",label.Data(),power,threshold),.024,62,21);Text(.5,.877,TString(direction).ReplaceAll("train","Response ").ReplaceAll("_validate"," / validation "),.022,42,21);Text(.5,.105,"Corrected and particle-level signals use the same angular normalization window.",.017,42,21);Text(.5,.075,"Saved statistical covariance; missing corrected/truth cross covariance uses the independent marginal approximation.",.015,42,21);Text(.5,.046,"OO/pp retains the common pp reference across centralities. Iteration settings are working choices.",.015,42,21);Text(.5,.019,"AN2023_081_v13 Figs211,212,216; double ratio extends the individual-system closure.",.014,42,21);}
}

void drawANFullClosure(const char* inputPath,const char* figureDirectory,const char* canvasPath){
 using namespace ANFullClosure;gROOT->SetBatch(true);TH1::AddDirectory(false);gStyle->SetOptStat(0);gStyle->SetOptTitle(0);gStyle->SetEndErrorSize(0);TFile input(inputPath,"READ");Need(!input.IsZombie(),"Missing evaluated full-chain MC input; no placeholder plots are produced");Get<TNamed>(&input,"Metadata");double low=Get<TParameter<double>>(&input,"NormalizationLow")->GetVal(),high=Get<TParameter<double>>(&input,"NormalizationHigh")->GetVal();std::vector<double> thresholds;std::stringstream items(Get<TNamed>(&input,"TrackThresholds")->GetTitle());std::string item;while(std::getline(items,item,','))thresholds.push_back(std::stod(item));Need(!thresholds.empty(),"No requested thresholds");Need(gSystem->AccessPathName(canvasPath),"Choose a fresh canvas artifact");TFile archive(canvasPath,"CREATE");Need(!archive.IsZombie(),"Cannot create canvas archive");gSystem->mkdir(figureDirectory,true);
 for(TString channel:{TString("OO_C0-30"),TString("OO_C30-50"),TString("OO_C50-90"),TString("pp_C-1-100"),TString("OOpp_C0-30"),TString("OOpp_C30-50"),TString("OOpp_C50-90")})for(int power:{1,2}){
  bool doubleRatio=channel.BeginsWith("OOpp");TString group=Form("%s_n%d",channel.Data(),power);auto* source=input.GetDirectory(group);Need(source,"Missing complete closure group "+group);TString pdf=Form("%s/%s_%s.pdf",figureDirectory,doubleRatio?"OOppFullClosure":"FullClosure",group.Data());Need(gSystem->AccessPathName(pdf),"Choose a fresh figure directory");auto* saved=archive.mkdir(group);bool first=true;
  for(double threshold:thresholds)for(TString direction:{TString("trainA_validateB"),TString("trainB_validateA")}){
   auto* data=source->GetDirectory(Form("T%g/%s",threshold,direction.Data()));Need(data,"Missing reciprocal closure data");TCanvas canvas(Form("%s_T%g_%s",group.Data(),threshold,direction.Data()),"",1500,900);canvas.SetMargin(0,0,0,0);
   for(int column=0;column<3;++column){int jetLow=40+40*column;auto* jet=data->GetDirectory(Form("J%d_%d",jetLow,jetLow+40));Need(jet,"Missing reporting jet");if(doubleRatio){auto* pad=Pad(canvas,column,false,true);Ratio(jet,pad,"doubleClosure",low,high,true);Text(.20,.925,Form("%d < p_{T}^{jet} < %d GeV",jetLow,jetLow+40),.048,62);}else{Spectrum(jet,Pad(canvas,column,true),jetLow,low,high);Ratio(jet,Pad(canvas,column,false),"closure",low,high);}}
   TString label=channel.BeginsWith("pp_")?"pp":TString("OO ")+TString(channel(channel.Index("C")+1,channel.Length()))+"%";Header(canvas,label,power,threshold,direction,doubleRatio);canvas.Modified();canvas.Update();if(first){canvas.Print(pdf+"[");first=false;}canvas.Print(pdf);saved->cd();canvas.Write(Form("T%g_%s",threshold,direction.Data()));
  }
  TCanvas close;close.Print(pdf+"]");std::cout<<"AN_FULL_CLOSURE_PDF "<<pdf<<" pages="<<2*thresholds.size()<<std::endl;
 }
 archive.cd();TNamed("Input",inputPath).Write();TNamed("Reference","AN2023_081_v13 Figs211,212,216 plus OO/pp double closure").Write();archive.Close();
}
