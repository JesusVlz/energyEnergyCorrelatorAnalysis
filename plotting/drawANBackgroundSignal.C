#include "JDrawer.h"
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVectorD.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

// Numerical products and their support decisions are prepared separately.
// JDrawer gives the same ROOT font/axis conventions as the AN plotting macros.
namespace ANBackgroundSignal {
void Need(bool b,const TString& s){if(!b)throw std::runtime_error(s.Data());}
template<class T>T* Get(TDirectory* d,const TString& s){auto* p=dynamic_cast<T*>(d->Get(s));Need(p,"Missing "+s);return p;}
void Text(double x,double y,const TString& label,double size=.025,int font=42,int align=11){TLatex t;t.SetNDC();t.SetTextFont(font);t.SetTextSize(size);t.SetTextAlign(align);t.DrawLatex(x,y,label);}
JDrawer* Drawer(bool logx,bool logy){static auto* d=new JDrawer();d->Reset();d->SetFont(42);d->SetLogX(logx);d->SetLogY(logy);d->SetTickX(true);d->SetTickY(true);d->SetTitleSizeX(.055);d->SetTitleSizeY(.055);d->SetLabelSizeX(.045);d->SetLabelSizeY(.045);d->SetTitleOffsetX(1.1);d->SetTitleOffsetY(1.48);d->SetNDivisionsY(505);return d;}
void DrawPanel(TCanvas& canvas,TDirectory* source,const TString& unique){
 auto* b=Get<TVectorD>(source,"bounds");auto* limits=Get<TVectorD>(source,"limits");canvas.cd();auto* pad=new TPad(unique,"",(*b)[0],(*b)[1],(*b)[2],(*b)[3]);pad->SetLeftMargin(.18);pad->SetRightMargin(.04);pad->SetBottomMargin(.20);pad->SetTopMargin(.12);pad->SetTicks(1,1);pad->Draw();pad->cd();
 std::vector<std::unique_ptr<TGraphErrors>> curves;TIter next(source->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(next()))if(TString(key->GetName()).BeginsWith("curve")){auto* g=Get<TGraphErrors>(source,key->GetName());curves.emplace_back(dynamic_cast<TGraphErrors*>(g->Clone()));}
 double low=1e300,high=-1e300;for(auto& g:curves)for(int i=0;i<g->GetN();++i)if(g->GetPointX(i)>=(*limits)[0]&&g->GetPointX(i)<=(*limits)[1]){double y=g->GetPointY(i),e=g->GetErrorY(i);if(!(*limits)[5]||y-e>0)low=std::min(low,y-e);high=std::max(high,y+e);}
 double ymin=(*limits)[2],ymax=(*limits)[3];if(!(*limits)[5]){if(std::isfinite((*limits)[6])){low=std::min(low,(*limits)[6]);high=std::max(high,(*limits)[6]);}double span=std::max(high-low,std::max(std::abs(high)*.1,1e-6));ymin=low-.12*span;ymax=high+.65*span;}else {ymin=low*.8;ymax=high*std::pow(std::max(high/low,2.),.6);}
 auto* frame=new TH1D("frame_"+unique,"",1,(*limits)[0],(*limits)[1]);frame->SetDirectory(nullptr);frame->SetBit(kCanDelete);frame->SetMinimum(ymin);frame->SetMaximum(ymax);Drawer((*limits)[4],(*limits)[5])->DrawHistogramToPad(frame,pad,Get<TNamed>(source,"xtitle")->GetTitle(),Get<TNamed>(source,"ytitle")->GetTitle(),"","AXIS");
 if(std::isfinite((*limits)[6])&&(*limits)[6]>=ymin&&(*limits)[6]<=ymax){TLine unity((*limits)[0],(*limits)[6],(*limits)[1],(*limits)[6]);unity.SetLineStyle(2);unity.SetLineColor(kGray+1);unity.DrawClone();}
 int columns=curves.size()>4?2:1;double height=std::min(.29,.05*std::ceil(double(curves.size())/columns));TLegend legend(.23,.84-height,.94,.84);legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetTextFont(42);legend.SetTextSize(curves.size()>4?.036:.043);legend.SetNColumns(columns);
 for(auto& g:curves){bool fit=g->GetMarkerStyle()==1;g->Draw(fit?"L SAME":"LPZ SAME");legend.AddEntry(g.get(),g->GetTitle(),fit?"l":"lp");}legend.DrawClone();Text(.19,.925,Get<TNamed>(source,"title")->GetTitle(),.048,62);pad->RedrawAxis();
 // Keep graph primitives alive with the pad until the canvas is serialized.
 for(auto& g:curves){g->SetBit(kCanDelete);g.release();}
}
}
void drawANBackgroundSignal(const char* inputPath="projected/AN_sections_20261201/7E/products.root",const char* figureDirectory="figures/AN_sections_20261201/7E",const char* canvasPath="projected/AN_sections_20261201/7E/canvases.root"){
 using namespace ANBackgroundSignal;gROOT->SetBatch(true);TH1::AddDirectory(false);gStyle->SetOptTitle(0);gStyle->SetOptStat(0);gStyle->SetEndErrorSize(0);TFile input(inputPath,"READ");Need(!input.IsZombie(),"Cannot read 7E inputs");auto* pages=input.GetDirectory("render_pages");Need(pages,"No render pages");gSystem->mkdir(figureDirectory,true);TFile archive(canvasPath,"RECREATE");Need(!archive.IsZombie(),"Cannot create canvas archive");
 std::map<TString,int> counts,seen;TIter count(pages->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(count())){auto* page=pages->GetDirectory(key->GetName());counts[Get<TNamed>(page,"pdf")->GetTitle()]++;}
 TIter next(pages->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(next())){auto* page=pages->GetDirectory(key->GetName());TString name=key->GetName();TCanvas canvas(name,"",1600,1000);canvas.SetMargin(0,0,0,0);TIter panels(page->GetListOfKeys());while(auto* pk=dynamic_cast<TKey*>(panels()))if(auto* pd=page->GetDirectory(pk->GetName()))DrawPanel(canvas,pd,name+"_"+pk->GetName());
 auto* covarianceScope=dynamic_cast<TNamed*>(page->Get("covariance_scope"));bool resolvedCovariance=covarianceScope&&TString(covarianceScope->GetTitle()).Length()>0;canvas.cd();Text(.032,.967,"CMS",.028,62);Text(.117,.967,"Work in progress",.021,52);Text(.966,.967,"5.36 TeV",.024,42,31);Text(.5,.935,Get<TNamed>(page,"title")->GetTitle(),.025,62,21);Text(.5,.900,Get<TNamed>(page,"subtitle")->GetTitle(),.018,42,21);Text(.5,.043,Get<TNamed>(page,"footer")->GetTitle(),.014,42,21);Text(.5,.019,TString(Get<TNamed>(page,"title")->GetTitle()).Contains("Generator")?"Unsplit generator estimator baseline only; no unfolding, detector correction, reciprocal split test or post-unfolding adjustment validation.":resolvedCovariance?"Threshold-resolved per-jet covariance; DATA producer lineage unverified. Background K and n=1 to n=2 transfer remain conditional.":"Conditional DATA corrections: the n=1 peak shift is shared with n=2; full-chain MC validation and final iteration choices are pending.",.014,42,21);
 canvas.Modified();canvas.Update();TString pdfname=Get<TNamed>(page,"pdf")->GetTitle();TString path=TString(figureDirectory)+"/"+pdfname;int n=++seen[pdfname];if(n==1)canvas.Print(path+"[");canvas.Print(path);if(n==counts[pdfname])canvas.Print(path+"]");archive.cd();canvas.Write(name);std::cout<<"AN_BACKGROUND_SIGNAL_PAGE "<<name<<" "<<path<<std::endl;
 }
 archive.cd();TNamed("Input",inputPath).Write();TNamed("Reference","AN2023_081_v13 Figs131,133-134,144-146,273/276").Write();archive.Close();
}
