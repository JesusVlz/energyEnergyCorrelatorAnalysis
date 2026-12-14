#include "JDrawer.h"
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// AN2023_081_v13: Figs285/288 (evaluated sources),291/294 (final shapes/ratio).
// Missing background transfers or systematic sources never create fake curves.
namespace ANSystematicsResults {
void Need(bool ok,const TString& msg){if(!ok)throw std::runtime_error(msg.Data());}
template<class T>T* Get(TDirectory* d,const TString& n){auto* p=dynamic_cast<T*>(d->Get(n));Need(p,"Missing "+n);return p;}
void Text(double x,double y,const TString& s,double size=.03,int font=42,int align=11,int color=kBlack){TLatex l;l.SetNDC();l.SetTextSize(size);l.SetTextFont(font);l.SetTextAlign(align);l.SetTextColor(color);l.DrawLatex(x,y,s);}
std::vector<TString> Directories(TDirectory* d){std::vector<TString> out;if(!d)return out;TIter iter(d->GetListOfKeys());while(auto* k=dynamic_cast<TKey*>(iter()))if(TString(k->GetClassName()).Contains("TDirectory"))out.push_back(k->GetName());return out;}
JDrawer* Drawer(bool logX,bool logY=false){static auto* d=new JDrawer();d->Reset();d->SetFont(42);d->SetLogX(logX);d->SetLogY(logY);d->SetTickX(true);d->SetTickY(true);d->SetTitleSizeX(.060);d->SetTitleSizeY(.058);d->SetLabelSizeX(.048);d->SetLabelSizeY(.048);d->SetTitleOffsetX(1.15);d->SetTitleOffsetY(1.45);d->SetNDivisionsY(505);return d;}
TPad* Pad(TCanvas& c,const TString& name,double x1,double y1,double x2,double y2,double bottom=.18){c.cd();auto* p=new TPad(name,"",x1,y1,x2,y2);p->SetLeftMargin(.18);p->SetRightMargin(.035);p->SetBottomMargin(bottom);p->SetTopMargin(.12);p->SetTicks(1,1);p->Draw();p->cd();return p;}
void Header(TCanvas& c,const TString& title,const TString& subtitle){c.cd();Text(.032,.962,"CMS",.028,62);Text(.117,.962,"Work in progress",.021,52);Text(.967,.962,"5.36 TeV",.024,42,31);Text(.5,.925,title,.027,62,21);Text(.5,.893,subtitle,.020,42,21);}
void Frame(TPad* pad,double low,double high,const TString& y,bool logY=false){auto* f=new TH1D(TString("frame_")+pad->GetName(),"",100,.008,.39);f->SetDirectory(nullptr);f->SetBit(kCanDelete);f->SetMinimum(low);f->SetMaximum(high);Drawer(true,logY)->DrawHistogramToPad(f,pad,"#Deltar",y,"","AXIS");}
void Unity(){TLine l(.008,1,.39,1);l.SetLineStyle(2);l.SetLineColor(kGray+2);l.DrawClone();}
int Color(int i){const int colors[]={kRed+1,kBlue+1,kBlack,kMagenta+1,kGreen+2,kOrange+7,kCyan+2};return colors[i%7];}
TGraphErrors* Graph(TH1D* h,int color,int marker,TH1D* mask=nullptr,bool errors=true){auto* g=new TGraphErrors();g->SetBit(kCanDelete);int n=0;for(int i=1;i<=h->GetNbinsX();++i){double x=h->GetBinCenter(i);if(x<.008||x>.39||(mask&&mask->GetBinContent(i)<.5))continue;g->SetPoint(n,x,h->GetBinContent(i));g->SetPointError(n,0,errors?h->GetBinError(i):0);++n;}g->SetLineColor(color);g->SetMarkerColor(color);g->SetMarkerStyle(marker);g->SetMarkerSize(.70);g->SetLineWidth(1);return g;}
void Range(TH1D* h,double& minimum,double& maximum,TH1D* mask=nullptr,bool errors=true){for(int i=1;i<=h->GetNbinsX();++i)if(h->GetBinCenter(i)>=.008&&h->GetBinCenter(i)<=.39&&(!mask||mask->GetBinContent(i)>.5)){double y=h->GetBinContent(i),e=errors?h->GetBinError(i):0;minimum=std::min(minimum,y-e);maximum=std::max(maximum,y+e);}}
void Conditional(TFile& input,const TString& base,TFile& archive){auto* ppPrescription=dynamic_cast<TNamed*>(input.Get("PPBackgroundPrescription"));bool ppUnsubtracted=ppPrescription&&TString(ppPrescription->GetTitle())=="unsubtracted";auto* root=input.GetDirectory("Conditional9");if(!root)return;gSystem->mkdir(base+"/9",true);
 for(const auto& channel:Directories(root)){auto* group=root->GetDirectory(channel);TString pdf=base+"/9/CorrectedEEC_OO_over_pp_conditional_"+(ppUnsubtracted?TString("ppUnsubtracted_"):TString("ppMixedSubtracted_"))+channel+".pdf";Need(gSystem->AccessPathName(pdf),"Output PDF exists: "+pdf);int pages=0;auto counts=Directories(group);Need(!counts.empty(),"Empty conditional result group");
  for(const auto& ppCount:counts){auto* page=group->GetDirectory(ppCount);TCanvas c(channel+"_"+ppCount,"",1500,950);c.SetMargin(0,0,0,0);
   for(int column=0;column<3;++column){int low=40+40*column;auto* jet=page->GetDirectory(Form("J%d_%d",low,low+40));Need(jet,"Missing reporting jet bin");
    auto* upper=Pad(c,Form("upper_%d",column),.01+.33*column,.445,.34+.33*column,.835,.18);double ymin=1.e100,ymax=-1.e100;bool logY=true;const char* names[]={"OO_n1","OO_n2","pp_n1","pp_n2"};
    for(const auto& name:names){auto* h=Get<TH1D>(jet,name);Range(h,ymin,ymax);for(int i=1;i<=h->GetNbinsX();++i)if(h->GetBinCenter(i)>=.008&&h->GetBinCenter(i)<=.39&&h->GetBinContent(i)<=0)logY=false;}
    if(logY){ymin=std::max(ymin*.55,1.e-7);ymax*=3.;}else{double span=ymax-ymin;ymin=std::min(0.,ymin-.12*span);ymax+=.25*span;}
    Frame(upper,ymin,ymax,"Signal EEC / signal integral",logY);for(int i=0;i<4;++i)Graph(Get<TH1D>(jet,names[i]),Color(i),i<2?20:24)->Draw("LP SAME");Text(.20,.925,Form("%d < p_{T}^{jet} < %d GeV",low,low+40),.052,62);if(!logY)Text(.21,.19,"Signed signal bins retained",.035,42);upper->RedrawAxis();
    auto* lower=Pad(c,Form("lower_%d",column),.01+.33*column,.15,.34+.33*column,.445,.21);double rmin=.8,rmax=1.2;for(int power:{1,2})Range(Get<TH1D>(jet,Form("ratio_n%d",power)),rmin,rmax,Get<TH1D>(jet,Form("ratio_support_n%d",power)));double span=rmax-rmin;rmin-=span*.12;rmax+=span*.20;Frame(lower,rmin,rmax,"OO / pp");Unity();for(int power:{1,2})Graph(Get<TH1D>(jet,Form("ratio_n%d",power)),Color(power-1),power==1?20:21,Get<TH1D>(jet,Form("ratio_support_n%d",power)))->Draw("LP SAME");lower->RedrawAxis();
   }
   int n=TString(ppCount).ReplaceAll("ppN","").Atoi();Header(c,"9  |  Conditional corrected DATA EECs and OO/pp",TString(channel).ReplaceAll("OO_C","OO ")+Form("%%  |  OO working N = 5; pp candidate N = %d; p_{T}^{trk} > 2 GeV",n));c.cd();
   TLegend legend(.20,.837,.84,.866);legend.SetNColumns(4);legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetTextFont(62);legend.SetTextSize(.018);std::vector<std::unique_ptr<TGraph>> proxies;
   const char* labels[]={"OO n = 1","OO n = 2","pp n = 1","pp n = 2"};for(int i=0;i<4;++i){auto p=std::make_unique<TGraph>();p->SetLineColor(Color(i));p->SetMarkerColor(Color(i));p->SetMarkerStyle(i<2?20:24);legend.AddEntry(p.get(),labels[i],"lp");proxies.push_back(std::move(p));}legend.DrawClone();
   Text(.5,.108,ppUnsubtracted?"pp unsubtracted (repository baseline); OO mixed-cone signal. Unit area: FindBin(0.008) through FindBin(0.39).":"pp and OO mixed-cone signals: conditional subtraction comparison. Unit area: FindBin(0.008) through FindBin(0.39).",.016,42,21);
   Text(.5,.079,input.Get("InputCovarianceScope")&&TString(Get<TNamed>(&input,"InputCovarianceScope")->GetTitle()).Length()>0?"Threshold-resolved per-jet covariance, DATA producer lineage unverified; fixed response and background K/yield factors.":"Conditional statistical errors include normalization covariance; fixed response and background K/yield factors.",.016,42,21);
   Text(.5,.052,"Background factors are diagnostic WARNING values; MC full-chain qualification and evaluated systematics remain unavailable.",.015,42,21);
   Text(.5,.025,"pp N = 5#font[122]{-}8 are separate candidates. Unsupported channels are documented in coverage.json; no final nominal or total band.",.015,42,21);
   c.Modified();c.Update();if(pages==0)c.Print(pdf+"[");c.Print(pdf);auto* saved=archive.GetDirectory("Conditional9/"+channel);if(!saved){auto* ar=archive.GetDirectory("Conditional9")?archive.GetDirectory("Conditional9"):archive.mkdir("Conditional9");saved=ar->GetDirectory(channel)?ar->GetDirectory(channel):ar->mkdir(channel);}saved->cd();c.Write(ppCount);++pages;
  }
  TCanvas close;close.Print(pdf+"]");std::cout<<"AN_SECTION9_PDF "<<pdf<<" pages="<<pages<<std::endl;
 }
}
void Evaluated(TFile& input,const TString& base,TFile& archive){
 auto* source=input.GetDirectory("Evaluated8A");if(!source)return;for(const auto& id:Directories(source)){
  auto* d=source->GetDirectory(id);auto* nominal=Get<TH1D>(d,"nominal");int count=Get<TParameter<int>>(d,"variation_count")->GetVal();TString label=Get<TNamed>(d,"label")->GetTitle();gSystem->mkdir(base+"/8A",true);TString pdf=base+"/8A/Variations_"+id+".pdf";Need(gSystem->AccessPathName(pdf),"Output exists");TCanvas c("variation_"+id,"",1000,850);c.SetMargin(0,0,0,0);
  auto* top=Pad(c,"top_"+id,.08,.41,.94,.84,.12);double ymin=1.e100,ymax=-1.e100;Range(nominal,ymin,ymax);for(int i=0;i<count;++i)Range(Get<TH1D>(d,Form("variation%d",i)),ymin,ymax,nullptr,false);double span=ymax-ymin;Frame(top,std::min(0.,ymin-.08*span),ymax+.18*span,TString(Get<TNamed>(d,"kind")->GetTitle())=="OO/pp"?"OO / pp":"Final EEC");Graph(nominal,kBlack,20)->Draw("LP SAME");for(int i=0;i<count;++i)Graph(Get<TH1D>(d,Form("variation%d",i)),Color(i),24,nullptr,false)->Draw("LP SAME");top->RedrawAxis();
  auto* bottom=Pad(c,"bottom_"+id,.08,.14,.94,.41,.22);double rmin=.9,rmax=1.1;for(int i=0;i<count;++i)Range(Get<TH1D>(d,Form("variation_ratio%d",i)),rmin,rmax,Get<TH1D>(d,Form("variation_support%d",i)),false);span=rmax-rmin;Frame(bottom,rmin-span*.12,rmax+span*.2,"Variation / nominal");Unity();for(int i=0;i<count;++i)Graph(Get<TH1D>(d,Form("variation_ratio%d",i)),Color(i),24,Get<TH1D>(d,Form("variation_support%d",i)),false)->Draw("LP SAME");bottom->RedrawAxis();Header(c,"8A  |  Evaluated DATA systematic variations",label);c.cd();
  TLegend legend(.16,.842,.91,.878);legend.SetNColumns(std::min(count+1,4));legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.015);std::vector<std::unique_ptr<TGraph>> proxies;
  auto central=std::make_unique<TGraph>();central->SetLineColor(kBlack);central->SetMarkerColor(kBlack);central->SetMarkerStyle(20);legend.AddEntry(central.get(),"Nominal","lp");proxies.push_back(std::move(central));
  for(int i=0;i<count;++i){auto p=std::make_unique<TGraph>();p->SetLineColor(Color(i));p->SetMarkerColor(Color(i));p->SetMarkerStyle(24);legend.AddEntry(p.get(),Get<TNamed>(d,Form("variation_label%d",i))->GetTitle(),"lp");proxies.push_back(std::move(p));}legend.DrawClone();Text(.5,.075,"Final DATA variations include affected unfolding, background subtraction and normalization steps.",.016,42,21);Text(.5,.044,"Variation curves display shifts of central values; their statistical errors are not an independent uncertainty source.",.016,42,21);c.Print(pdf);archive.cd();c.Write("8A_"+id);
 }
 auto* summary=input.GetDirectory("Evaluated8B");if(!summary)return;for(const auto& id:Directories(summary)){
  auto* d=summary->GetDirectory(id);int count=Get<TParameter<int>>(d,"source_count")->GetVal();TString label=Get<TNamed>(d,"label")->GetTitle();gSystem->mkdir(base+"/8B",true);TString pdf=base+"/8B/Uncertainties_"+id+".pdf";Need(gSystem->AccessPathName(pdf),"Output exists");TCanvas c("uncertainties_"+id,"",1000,800);c.SetMargin(0,0,0,0);auto* pad=Pad(c,"uncertainty_pad_"+id,.08,.17,.94,.84,.17);double ymin=0,ymax=0;Range(Get<TH1D>(d,"total_up"),ymin,ymax,nullptr,false);Range(Get<TH1D>(d,"total_down"),ymin,ymax,nullptr,false);for(int i=0;i<count;++i){Range(Get<TH1D>(d,Form("source_up%d",i)),ymin,ymax,nullptr,false);Range(Get<TH1D>(d,Form("source_down%d",i)),ymin,ymax,nullptr,false);}Frame(pad,0,std::max(ymax*1.35,1.e-6),"Relative uncertainty");for(int i=0;i<count;++i){auto* upper=Get<TH1D>(d,Form("source_up%d",i));auto* lower=Get<TH1D>(d,Form("source_down%d",i));Graph(upper,Color(i),20,Get<TH1D>(d,"support"),false)->Draw("LP SAME");auto* g=Graph(lower,Color(i),24,Get<TH1D>(d,"support"),false);g->SetLineStyle(2);g->Draw("LP SAME");}auto* high=Graph(Get<TH1D>(d,"total_up"),kBlack,20,Get<TH1D>(d,"support"),false);high->SetLineWidth(3);high->Draw("LP SAME");auto* low=Graph(Get<TH1D>(d,"total_down"),kBlack,24,Get<TH1D>(d,"support"),false);low->SetLineWidth(3);low->SetLineStyle(2);low->Draw("LP SAME");pad->RedrawAxis();Header(c,"8B  |  Evaluated systematic uncertainties.",label);c.cd();
  TLegend legend(.16,.842,.91,.878);legend.SetNColumns(std::min(count+1,4));legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.015);std::vector<std::unique_ptr<TGraph>> proxies;
  for(int i=0;i<count;++i){auto p=std::make_unique<TGraph>();p->SetLineColor(Color(i));p->SetMarkerColor(Color(i));p->SetMarkerStyle(20);legend.AddEntry(p.get(),Get<TNamed>(d,Form("source_label%d",i))->GetTitle(),"lp");proxies.push_back(std::move(p));}
  TGraph total;total.SetLineColor(kBlack);total.SetLineWidth(3);total.SetMarkerStyle(20);legend.AddEntry(&total,"Combined evaluated sources","lp");legend.DrawClone();Text(.5,.10,"Solid/filled: upward; dashed/open: downward. Black: combination with the manifest's documented source correlations.",.016,42,21);Text(.5,.064,"Same evaluated sources as 8A; statistical errors separate. Deferred and missing sources remain pending.",.016,42,21);c.Print(pdf);archive.cd();c.Write("8B_"+id);
 }
 auto* results=input.GetDirectory("Evaluated9");if(!results)return;for(const auto& id:Directories(results)){
  auto* d=results->GetDirectory(id);auto* nominal=Get<TH1D>(d,"nominal");auto* up=Get<TH1D>(d,"systematic_up");auto* down=Get<TH1D>(d,"systematic_down");bool complete=Get<TParameter<int>>(d,"all_required_sources_evaluated")->GetVal();TString label=Get<TNamed>(d,"label")->GetTitle();bool ratio=TString(Get<TNamed>(d,"kind")->GetTitle())=="OO/pp";gSystem->mkdir(base+"/9",true);TString pdf=base+"/9/EvaluatedResult_"+id+".pdf";Need(gSystem->AccessPathName(pdf),"Output exists");TCanvas c("evaluated_result_"+id,"",1000,800);c.SetMargin(0,0,0,0);auto* pad=Pad(c,"result_pad_"+id,.08,.17,.94,.84,.17);
  double ymin=1.e100,ymax=-1.e100;Range(nominal,ymin,ymax);for(int i=1;i<=nominal->GetNbinsX();++i)if(nominal->GetBinCenter(i)>=.008&&nominal->GetBinCenter(i)<=.39){ymin=std::min(ymin,nominal->GetBinContent(i)-down->GetBinContent(i));ymax=std::max(ymax,nominal->GetBinContent(i)+up->GetBinContent(i));}double span=ymax-ymin;Frame(pad,std::min(0.,ymin-span*.10),ymax+span*.25,ratio?"OO / pp":"Corrected EEC");
  auto* band=new TGraphAsymmErrors();band->SetBit(kCanDelete);int index=0;for(int i=1;i<=nominal->GetNbinsX();++i){double x=nominal->GetBinCenter(i);if(x<.008||x>.39)continue;band->SetPoint(index,x,nominal->GetBinContent(i));band->SetPointError(index,x-nominal->GetXaxis()->GetBinLowEdge(i),nominal->GetXaxis()->GetBinUpEdge(i)-x,down->GetBinContent(i),up->GetBinContent(i));++index;}band->SetFillColorAlpha(kAzure+1,.3);band->SetLineColor(kAzure+1);band->Draw("2 SAME");if(ratio)Unity();auto* points=Graph(nominal,kBlack,20);points->Draw("P SAME");TLegend legend(.23,.70,.80,.85);legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.035);legend.AddEntry(points,"Statistical uncertainty","pe");legend.AddEntry(band,complete?"Evaluated systematic uncertainty":"Partial evaluated systematic uncertainty","f");legend.DrawClone();pad->RedrawAxis();Header(c,complete?"9  |  Corrected DATA with evaluated uncertainties":"9  |  DATA result with partial evaluated sources",label);c.cd();Text(.5,.10,complete?"All required sources declared evaluated in the supplied DATA manifest.":"INCOMPLETE SYSTEMATICS: only supplied evaluated sources are shown; missing sources are not zero.",.017,complete?42:62,21);Text(.5,.064,"Systematic combination follows the documented source-correlation matrix; no missing source is synthesized.",.016,42,21);c.Print(pdf);archive.cd();c.Write("9_evaluated_"+id);
 }

}
}
void drawANSystematicsResults(const char* inputPath,const char* figureBase,const char* canvasPath){using namespace ANSystematicsResults;gROOT->SetBatch(true);TH1::AddDirectory(false);gStyle->SetOptStat(0);gStyle->SetOptTitle(0);gStyle->SetEndErrorSize(0);TFile input(inputPath,"READ");Need(!input.IsZombie(),"Missing prepared DATA products");Need(gSystem->AccessPathName(canvasPath),"Canvas output exists");TFile archive(canvasPath,"CREATE");Need(!archive.IsZombie(),"Cannot create canvas output");Conditional(input,figureBase,archive);Evaluated(input,figureBase,archive);archive.cd();TNamed("Input",inputPath).Write();TNamed("Reference","AN2023_081_v13 Figs285,288,291,294").Write();archive.Close();}
