// Fig. 79-style display of the existing run3_study.py diagnostic, no solver here.
#include <TFile.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TNamed.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <map>
#include <stdexcept>
#include <vector>

namespace Run3IterationPlot {
void Require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
std::map<int,double> Points(TGraph& graph){std::map<int,double> out;for(int p=0;p<graph.GetN();++p){double x,y;graph.GetPoint(p,x,y);int k=std::lround(x);Require(std::isfinite(x)&&std::isfinite(y)&&k>=1&&k<=20&&std::abs(x-k)<1e-8&&out.emplace(k,y).second,"Invalid chi2 iteration");}Require(out.size()==20,"Incomplete chi2 scan");return out;}
}
void plotRun3IterationClosure(const char* input,const char* output,const char* label,int jet,double low,double high){
  using namespace Run3IterationPlot;gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetPalette(kRainBow);
  TFile file(input,"READ");Require(!file.IsZombie(),"Missing completed scan");
  TGraphErrors* ratios[2][20];TGraph* chi[2];double rlo=1,rhi=1,xlo=1e99,xhi=0,clo=0,chiMax=0;
  for(int s=0;s<2;++s){chi[s]=dynamic_cast<TGraph*>(file.Get(Form("chi2_split%d_jet%d",s+1,jet)));Require(chi[s],"Missing chi2 graph");for(auto [k,y]:Points(*chi[s])){clo=std::min(clo,y);chiMax=std::max(chiMax,y);}
    for(int k=1;k<=20;++k){auto* g=dynamic_cast<TGraphErrors*>(file.Get(Form("ratio_split%d_k%d_jet%d",s+1,k,jet)));Require(g&&g->GetN()>0,"Missing supported ratio graph");ratios[s][k-1]=g;
      for(int p=0;p<g->GetN();++p){double x,y;g->GetPoint(p,x,y);double e=g->GetErrorY(p);Require(std::isfinite(x)&&x>0&&std::isfinite(y)&&std::isfinite(e),"Invalid ratio point");rlo=std::min(rlo,y-e);rhi=std::max(rhi,y+e);xlo=std::min(xlo,x-g->GetErrorX(p));xhi=std::max(xhi,x+g->GetErrorX(p));}}
  }
  Require(xlo>0&&xhi>xlo,"Invalid angular support");double pad=std::max(.02,.10*(rhi-rlo));
  TGraph mean;mean.SetName("chi2_split_mean");auto p0=Points(*chi[0]),p1=Points(*chi[1]);for(int k=1;k<=20;++k)mean.SetPoint(k-1,k,.5*(p0.at(k)+p1.at(k)));
  TCanvas canvas("iterationClosure","",1800,650);canvas.Divide(3,1,.005,.005);
  std::vector<std::unique_ptr<TLegend>> legends;
  for(int s=0;s<2;++s){auto* panel=canvas.cd(s+1);panel->SetLeftMargin(.15);panel->SetBottomMargin(.14);panel->SetRightMargin(.025);panel->SetTopMargin(.04);panel->SetLogx();panel->SetTicks(1,1);
    auto* frame=panel->DrawFrame(xlo,rlo-pad,xhi,rhi+pad);frame->GetXaxis()->SetTitle("#Deltar");frame->GetYaxis()->SetTitle("Unfolded / truth (unit-area shapes)");frame->GetXaxis()->SetTitleSize(.046);frame->GetYaxis()->SetTitleSize(.046);frame->GetXaxis()->SetLabelSize(.04);frame->GetYaxis()->SetLabelSize(.04);
    TLine unity(xlo,1,xhi,1);unity.SetLineStyle(3);unity.DrawClone();auto leg=std::make_unique<TLegend>(.17,.15,.97,.34);leg->SetNColumns(4);leg->SetFillStyle(0);leg->SetBorderSize(0);leg->SetTextFont(42);leg->SetTextSize(.027);
    for(int k=1;k<=20;++k){auto* g=ratios[s][k-1];int color=gStyle->GetColorPalette((k-1)*(gStyle->GetNumberOfColors()-1)/19);g->SetLineColor(color);g->SetMarkerColor(color);g->SetLineWidth(1);g->SetMarkerStyle(20);g->SetMarkerSize(.35);g->Draw("LP SAME");leg->AddEntry(g,Form("%d iter",k),"l");}leg->Draw();legends.push_back(std::move(leg));
    TLatex text;text.SetNDC();text.SetTextFont(42);text.SetTextSize(.027);text.DrawLatex(.18,.96,"CMS Simulation Preliminary");text.SetTextSize(.031);text.DrawLatex(.18,.91,Form("%s; split %d",label,s+1));text.DrawLatex(.18,.86,Form("%.0f < jet p_{T} < %.0f GeV; particle p_{T} > 2 GeV",low,high));text.SetTextSize(.025);text.DrawLatex(.18,.81,"Closure diagnostic; supported bins only");
  }
  auto* panel=canvas.cd(3);panel->SetLeftMargin(.15);panel->SetRightMargin(.025);panel->SetBottomMargin(.14);panel->SetTopMargin(.04);panel->SetTicks(1,1);
  auto* frame=panel->DrawFrame(.5,clo,20.5,std::max(1.,chiMax*1.4));frame->GetXaxis()->SetTitle("Number of iterations");frame->GetYaxis()->SetTitle("Diagonal #chi^{2} to unity");frame->GetXaxis()->SetTitleSize(.046);frame->GetYaxis()->SetTitleSize(.046);
  TLegend legend(.18,.70,.95,.94);legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextFont(42);legend.SetTextSize(.033);
  for(int s=0;s<2;++s){chi[s]->SetMarkerColor(s?kRed:kBlack);chi[s]->SetLineColor(s?kRed:kBlack);chi[s]->SetMarkerStyle(s?20:21);chi[s]->Draw("LP SAME");legend.AddEntry(chi[s],Form("Split %d",s+1),"lp");}mean.SetLineColor(kBlue);mean.SetMarkerColor(kBlue);mean.SetMarkerStyle(23);mean.Draw("LP SAME");legend.AddEntry(&mean,"Mean of split 1 and split 2","lp");legend.Draw();
  TLatex note;note.SetNDC();note.SetTextFont(42);note.SetTextSize(.024);note.DrawLatex(.18,.64,"Truth Sumw2 proxy; no joint cross covariance");note.DrawLatex(.18,.60,"Descriptive statistic; no iteration frozen");
  canvas.SaveAs((std::string(output)+".png").c_str());canvas.SaveAs((std::string(output)+".pdf").c_str());TFile out((std::string(output)+".root").c_str(),"RECREATE");canvas.Write("canvas");mean.Write();for(int s=0;s<2;++s){chi[s]->Write();for(auto* g:ratios[s])g->Write();}TNamed("source",input).Write();TNamed("statistic","DIAGONAL_UNITY_DIAGNOSTIC: fixed support/variance mask across both splits and 20 iterations; truth Sumw2 proxy; joint cross covariance and response uncertainty absent. Mean is descriptive.").Write();
}
