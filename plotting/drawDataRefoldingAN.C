#include "JDrawer.h"
#include <TBox.h>
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Presentation follows AN2023_081_v13 Figs115–116/123–124 and the paired
// ratio/iteration panels in drawUnfoldingChi2Test.C. All arithmetic is prepared
// separately; JDrawer applies the repository's ROOT axis/marker conventions.
namespace ANDataRefolding {
void Need(bool ok,const TString& why){if(!ok)throw std::runtime_error(why.Data());}
template<class T>T* Get(TDirectory* d,const TString& name){auto* p=dynamic_cast<T*>(d->Get(name));Need(p,"Missing "+name);return p;}
void Text(double x,double y,const TString& label,double size=.035,int font=42,int align=11,int color=kBlack){TLatex t;t.SetNDC();t.SetTextSize(size);t.SetTextFont(font);t.SetTextAlign(align);t.SetTextColor(color);t.DrawLatex(x,y,label);}
TPad* Pad(TCanvas& canvas,const TString& name,int column,bool ratio){
 canvas.cd();double left=.01+column*.33,right=left+.33;
 auto* pad=new TPad(name,"",left,ratio?.49:.13,right,ratio?.87:.49);
 pad->SetLeftMargin(.18);pad->SetRightMargin(.035);pad->SetBottomMargin(.18);pad->SetTopMargin(.12);
 pad->SetTicks(1,1);pad->Draw();pad->cd();return pad;
}
JDrawer* Drawer(bool logX,bool logY=false){
 static auto* d=new JDrawer();d->Reset();d->SetFont(42);d->SetLogX(logX);d->SetLogY(logY);d->SetTickX(true);d->SetTickY(true);
 d->SetTitleSizeX(.06);d->SetTitleSizeY(.059);d->SetLabelSizeX(.048);d->SetLabelSizeY(.048);
 d->SetTitleOffsetX(1.17);d->SetTitleOffsetY(1.42);d->SetNDivisionsY(505);return d;
}
int Color(int n,bool pp){if(!pp)return n==5?kBlack:(n==4?kBlue+1:kRed+1);return n==5?kBlack:n==6?kBlue+1:n==7?kRed+1:kGreen+2;}
void Ratio(TDirectory* jet,TPad* pad,bool pp,int low){
 const std::vector<int> counts=pp?std::vector<int>{5,6,7,8}:std::vector<int>{4,5,6};
 std::vector<TH1D*> curves;double ymin=.8,ymax=1.2;
 for(int n:counts){auto* h=Get<TH1D>(jet,Form("N%d/shapeRatio",n));curves.push_back(h);
  for(int i=1;i<=h->GetNbinsX();++i)if(h->GetBinCenter(i)>=.008&&h->GetBinCenter(i)<=.39){double y=h->GetBinContent(i),e=h->GetBinError(i);ymin=std::min(ymin,y-e-.025);ymax=std::max(ymax,y+e+.025);}
 }
 auto* frame=new TH1D(Form("ratio_frame_%s",pad->GetName()),"",100,.008,.39);frame->SetDirectory(nullptr);frame->SetBit(kCanDelete);frame->SetMinimum(ymin);frame->SetMaximum(ymax);
 Drawer(true)->DrawHistogramToPad(frame,pad,"#Deltar","Refolded / measured","","AXIS");
 TLine unity(.008,1,.39,1);unity.SetLineStyle(2);unity.SetLineColor(kGray+2);unity.DrawClone();
 int index=0;for(int n:counts){auto* h=dynamic_cast<TH1D*>(curves[index++]->Clone());h->SetDirectory(nullptr);h->SetBit(kCanDelete);h->SetLineColor(Color(n,pp));h->SetMarkerColor(Color(n,pp));h->SetLineWidth(n==5&&!pp?2:1);h->SetMarkerStyle(n==5?20:n==4||n==6?24:n==7?25:26);h->SetMarkerSize(.65);h->GetXaxis()->SetRangeUser(.008,.39);h->Draw("E1 SAME");}
 Text(.19,.925,Form("%d < p_{T}^{jet} < %d GeV",low,low+40),.052,62);
 auto* yields=Get<TGraph>(jet,"windowYieldIterations");
 if(pp){double lowYield=1.e30,highYield=0;for(int n:{5,6,7,8}){lowYield=std::min(lowYield,yields->GetPointY(n-1));highYield=std::max(highYield,yields->GetPointY(n-1));}Text(.21,.225,Form("Y_{refold}/Y_{meas}: %.3f#font[122]{-}%.3f",lowYield,highYield),.039);}
 else Text(.21,.225,Form("Y_{refold}/Y_{meas} (N=5): %.3f",yields->GetPointY(4)),.039);
 pad->RedrawAxis();
}
void Score(TDirectory* jet,TPad* pad,bool pp,int low){
 auto* source=Get<TGraph>(jet,"chi2Iterations");double maximum=0.,minimum=1.e100;for(int i=0;i<source->GetN();++i){double y=source->GetPointY(i);Need(y>0,"Log score requires positive values");maximum=std::max(maximum,y);minimum=std::min(minimum,y);}minimum/=1.8;maximum*=2;
 auto* frame=new TH1D(Form("score_frame_%s",pad->GetName()),"",20,.5,20.5);frame->SetDirectory(nullptr);frame->SetBit(kCanDelete);frame->SetMinimum(minimum);frame->SetMaximum(maximum);frame->GetXaxis()->SetNdivisions(505);
 Drawer(false,true)->DrawHistogramToPad(frame,pad,"Number of iterations","AN diagnostic #chi^{2}","","AXIS");
 if(pp){TBox box(5,minimum,8,maximum);box.SetFillColor(kGray);box.SetFillStyle(3001);box.SetLineColor(0);box.DrawClone();}
 else {TLine line(5,minimum,5,maximum);line.SetLineStyle(2);line.SetLineColor(kGray+2);line.DrawClone();}
 auto* graph=dynamic_cast<TGraph*>(source->Clone());graph->SetBit(kCanDelete);graph->SetMarkerStyle(20);graph->SetMarkerSize(.6);graph->SetLineWidth(1);graph->Draw("LP SAME");
 for(int n:pp?std::vector<int>{5,6,7,8}:std::vector<int>{4,5,6}){TGraph selected(1);selected.SetPoint(0,n,source->GetPointY(n-1));selected.SetMarkerStyle(n==5?20:24);selected.SetMarkerSize(1.1);selected.SetMarkerColor(Color(n,pp));selected.DrawClone("P SAME");}
 Text(.22,.925,"Fixed-unity ratio score",.047,62);pad->RedrawAxis();
}
}

void drawDataRefoldingAN(const char* inputPath,const char* figureDirectory,const char* canvasPath){
 using namespace ANDataRefolding;gROOT->SetBatch(true);TH1::AddDirectory(false);gStyle->SetOptStat(0);gStyle->SetOptTitle(0);gStyle->SetEndErrorSize(0);
 TFile input(inputPath,"READ");Need(!input.IsZombie(),"Cannot read refolding products");Need(gSystem->AccessPathName(canvasPath),"Canvas output exists");TFile archive(canvasPath,"CREATE");Need(!archive.IsZombie(),"Cannot create canvases");gSystem->mkdir(figureDirectory,true);
 for(const TString& channel:{TString("OO_C0-30"),TString("OO_C30-50"),TString("OO_C50-90"),TString("pp_C-1-100")})for(int power:{1,2}){
  bool pp=channel.BeginsWith("pp");TString key=Form("%s_n%d",channel.Data(),power);auto* group=input.GetDirectory(key);Need(group,"Missing collision/exponent group");TString pdf=Form("%s/DataRefolding_%s.pdf",figureDirectory,key.Data());Need(gSystem->AccessPathName(pdf),"PDF exists: "+pdf);auto* saved=archive.mkdir(key);
  for(double threshold:{2.,2.5,3.}){
   auto* page=group->GetDirectory(Form("T%g",threshold));Need(page,"Missing threshold");TCanvas canvas(Form("%s_T%g",key.Data(),threshold),"",1500,900);canvas.SetMargin(0,0,0,0);
   for(int column=0;column<3;++column){int low=40+40*column;auto* jet=page->GetDirectory(Form("J%d_%d",low,low+40));Need(jet,"Missing jet bin");Ratio(jet,Pad(canvas,Form("ratio_%d",column),column,true),pp,low);Score(jet,Pad(canvas,Form("score_%d",column),column,false),pp,low);}
   canvas.cd();Text(.032,.960,"CMS",.028,62);Text(.117,.960,"Work in progress",.021,52);Text(.966,.960,"5.36 TeV",.024,42,31);
   TString system=pp?"pp":TString("OO ")+TString(channel(4,channel.Length()-4))+"%";
   Text(.5,.932,Form("7D  |  DATA refolding  |  %s  |  n = %d  |  p_{T}^{trk} > %g GeV",system.Data(),power,threshold),.026,62,21);
   Text(.5,.900,pp?"D'Agostini unfolding: pp candidates N = 5#font[122]{-}8; no nominal selected":"D'Agostini unfolding: OO working N = 5, nearby N = 4 and 6",.020,42,21);
   TLegend legend(.26,.864,.78,.887);legend.SetNColumns(pp?4:3);legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextSize(.018);legend.SetTextFont(62);std::vector<std::unique_ptr<TGraph>> proxies;
   for(int n:pp?std::vector<int>{5,6,7,8}:std::vector<int>{4,5,6}){auto p=std::make_unique<TGraph>();p->SetLineColor(Color(n,pp));p->SetMarkerColor(Color(n,pp));p->SetMarkerStyle(n==5?20:24);legend.AddEntry(p.get(),Form("N = %d%s",n,n==5&&!pp?" (working)":""),"lp");proxies.push_back(std::move(p));}legend.DrawClone();
   Text(.5,.092,"Shapes normalized separately using AN window 0.008 < #Deltar < 0.39 (inclusive native bins).",.016,42,21);
   Text(.5,.065,"#chi^{2}: fixed-unity ratio score; independent marginal errors, fixed normalizers; no calibrated p-value.",.015,42,21);
   Text(.5,.039,"Full truth range and efficiencies retained; refolded with saved unfolding response, no additive fake component.",.014,42,21);
   Text(.5,.016,"Inclusive DATA consistency check. Fixed-response DATA errors; raw yields and 160#font[122]{-}200 GeV control stored in backing products.",.014,42,21);
   canvas.Modified();canvas.Update();if(threshold==2)canvas.Print(pdf+"[");canvas.Print(pdf);saved->cd();canvas.Write(Form("T%g",threshold));if(threshold==3)canvas.Print(pdf+"]");
  }
  std::cout<<"AN_REFOLDING_PDF "<<pdf<<" pages=3"<<std::endl;
 }
 archive.cd();TNamed("Input",inputPath).Write();TNamed("Reference","AN2023_081_v13 Figs115–116,123–124; section7D DATA refolding").Write();archive.Close();
}
