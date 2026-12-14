#ifndef TRACKING_JUSSI_STYLE_H
#define TRACKING_JUSSI_STYLE_H
#include "../JDrawer.h"
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLine.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
namespace TrackingJussi {
inline void Require(bool ok,const std::string& why){if(!ok)throw std::runtime_error(why);}
inline std::vector<double> State(const TH1& h){
  std::vector<double> v={double(h.GetNbinsX()),h.GetEntries(),double(h.GetSumw2N())};
  for(int i=0;i<=h.GetNbinsX()+1;++i){
    v.push_back(h.GetXaxis()->GetBinLowEdge(i));v.push_back(h.GetXaxis()->GetBinUpEdge(i));
    v.push_back(h.GetBinContent(i));v.push_back(h.GetBinError(i));
    if(h.GetSumw2N())v.push_back(h.GetSumw2()->At(i));
  }
  return v;
}
inline std::vector<double> State(const TGraphErrors& g){
  std::vector<double> v={double(g.GetN())};
  for(int i=0;i<g.GetN();++i)for(double x:{g.GetPointX(i),g.GetPointY(i),g.GetErrorX(i),g.GetErrorY(i)})v.push_back(x);
  return v;
}
inline JDrawer* Drawer(bool eec=false){
  auto* d=new JDrawer();d->SetDefaultAppearanceSplitCanvas();
  // Preserve Jussi's centered ROOT axes and typefaces, enlarge for 3 panels/170 mm.
  d->SetCanvasSize(700,eec?1200:1000);d->SetSplitRatio(.32);
  // EEC has a dedicated metadata region above its frame; curves remain unobscured.
  d->SetMargins(.24,.04,eec?.32:.04,.12);
  d->SetTitleSizeX(42);d->SetTitleSizeY(42);d->SetLabelSizeX(37);d->SetLabelSizeY(37);
  d->SetTitleOffsetX(1.1);d->SetTitleOffsetY(1.7);
  return d;
}
inline void Style(TH1& h,int role){
  const int colors[]={38,kRed,kBlue},markers[]={21,20,20};
  h.SetLineColor(colors[role]);h.SetMarkerColor(colors[role]);h.SetMarkerStyle(markers[role]);h.SetMarkerSize(1.2);
}
inline void Style(TGraphErrors& g,int role){
  const int colors[]={38,kRed,kBlue},markers[]={21,20,20};
  g.SetLineColor(colors[role]);g.SetMarkerColor(colors[role]);g.SetMarkerStyle(markers[role]);g.SetMarkerSize(1.2);
}
inline void Text(double x,double y,const std::string& s,double size=39){
  TLatex t;t.SetNDC();t.SetTextFont(63);t.SetTextSize(size);t.DrawLatex(x,y,s.c_str());
}
}
#endif
