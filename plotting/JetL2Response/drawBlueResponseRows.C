#include "../JDrawer.h"
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TNamed.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Plot saved fit graphs only. This adapter deliberately contains no Fit call.
namespace BlueResponseRows {
void Check(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
std::vector<double> State(const TGraph& g) {
  std::vector<double> s={double(g.GetN())};
  for(int i=0;i<g.GetN();++i)for(double v:{g.GetPointX(i),g.GetPointY(i),
      g.GetErrorXlow(i),g.GetErrorXhigh(i),g.GetErrorYlow(i),g.GetErrorYhigh(i)}) {
    Check(std::isfinite(v),"Nonfinite stored graph point");s.push_back(v);
  }
  return s;
}
void Text(double x,double y,const std::string& value,double size,bool bold=false,int align=11) {
  TLatex t;t.SetNDC();t.SetTextFont(bold?63:43);t.SetTextSize(size);t.SetTextAlign(align);
  t.DrawLatex(x,y,value.c_str());
}
struct Curve {
  std::string channel,label,quantity,coordinate,key;
  std::unique_ptr<TGraph> graph;
};
std::pair<double,double> Range(const std::vector<Curve*>& curves,bool sigma) {
  double low=sigma?0.:.8,high=sigma?.3:1.2;
  for(auto* curve:curves)for(int i=0;i<curve->graph->GetN();++i) {
    const auto& g=*curve->graph;
    low=std::min(low,g.GetPointY(i)-g.GetErrorYlow(i));
    high=std::max(high,g.GetPointY(i)+g.GetErrorYhigh(i));
  }
  const double pad=.04*(high-low);
  if(!sigma||low<0)low-=pad;
  high+=pad;
  return {low,high};
}
void PointsAndLines(const TGraph& source,double scale) {
  const int blue=TColor::GetColor("#0072B2");
  std::unique_ptr<TGraph> shown(static_cast<TGraph*>(source.Clone()));
  shown->SetLineColor(blue);shown->SetMarkerColor(blue);
  shown->SetLineWidth(std::max(1,int(std::lround(scale))));
  shown->SetMarkerStyle(20);shown->SetMarkerSize(.4*scale);
  // Break straight segments across missing native bins. Never bridge gaps.
  TGraph segment;segment.SetLineColor(blue);segment.SetLineWidth(shown->GetLineWidth());
  for(int i=0;i<source.GetN();++i) {
    if(i>0) {
      Check(source.GetPointX(i)>source.GetPointX(i-1),"Unordered input graph");
      const double oldEdge=source.GetPointX(i-1)+source.GetErrorXhigh(i-1);
      const double newEdge=source.GetPointX(i)-source.GetErrorXlow(i);
      if(newEdge>oldEdge+1e-8*std::max(1.,std::abs(newEdge))) {
        if(segment.GetN()>1)segment.DrawClone("L SAME");
        segment.Set(0);
      }
    }
    segment.SetPoint(segment.GetN(),source.GetPointX(i),source.GetPointY(i));
  }
  if(segment.GetN()>1)segment.DrawClone("L SAME");
  shown->DrawClone("P SAME");
}
void Panel(TCanvas& canvas,const Curve& curve,int index,int columns,
           std::pair<double,double> range) {
  const double scale=columns==4?2.:1.;
  canvas.cd();
  auto* pad=new TPad((curve.channel+"_"+curve.quantity+"_"+curve.coordinate+"_pad").c_str(),"",
           double(index)/columns,.105,double(index+1)/columns,.745);
  pad->SetFillColor(kWhite);pad->SetTicks(1,1);pad->SetLeftMargin(columns==4?.275:.20);
  pad->SetRightMargin(.08);pad->SetTopMargin(.17);pad->SetBottomMargin(.22);pad->Draw();pad->cd();
  const bool pt=curve.coordinate=="pt",sigma=curve.quantity=="sigma";
  const double xmin=pt?50.:-1.6,xmax=pt?500.:1.6;
  TH1D frame((curve.channel+"_"+curve.quantity+"_"+curve.coordinate+"_frame").c_str(),"",1,xmin,xmax);
  frame.SetDirectory(nullptr);frame.SetStats(false);frame.SetMinimum(range.first);frame.SetMaximum(range.second);
  JDrawer drawer;drawer.SetFont(43);drawer.SetTitleSizeX(23*scale);drawer.SetTitleSizeY(23*scale);
  drawer.SetLabelSizeX(22*scale);drawer.SetLabelSizeY(22*scale);
  drawer.SetTitleOffsetX(1.35);drawer.SetTitleOffsetY(columns==4?1.15:1.55);
  drawer.DrawHistogramToCurrentCanvas(&frame,pt?"Gen jet p_{T} (GeV)":"Reco jet #eta (WTA)",
      sigma?"#sigma(q)":"#mu(q)","","AXIS");
  frame.GetXaxis()->SetNdivisions(pt?505:504);
  frame.GetYaxis()->SetNdivisions(504);frame.GetYaxis()->SetMaxDigits(7);frame.DrawCopy("AXIS");
  if(!sigma) {
    TLine line(xmin,1,xmax,1);line.SetLineColor(kGray+1);line.SetLineStyle(2);
    line.SetLineWidth(std::max(1,int(scale)));line.DrawClone();
  }
  PointsAndLines(*curve.graph,scale);
  Text(.5,.935,curve.label,22*scale,true,21);
  pad->RedrawAxis();pad->Modified();pad->Update();
  // Keep the drawn pad alive until the enclosing canvas is exported.
  canvas.cd();
}
void Sheet(const std::vector<Curve*>& curves,const std::string& stem,
           const std::string& title,const std::string& system,double recoMinimum,
           const std::string& out,TFile& numerical) {
  const int columns=curves.size();Check(columns==2||columns==4,"Expected two or four panels");
  const double scale=columns==4?2.:1.;
  TCanvas canvas(stem.c_str(),"Saved jet-response curves in blue",600*columns,columns==4?850:640);
  canvas.SetCanvasSize(600*columns,columns==4?850:640);canvas.SetFillColor(kWhite);
  Text(.022,.925,"CMS Simulation",28*scale,true);
  Text(.978,.925,"Work in progress",23*scale,false,31);
  Text(.022,.868,system,23*scale);
  Text(.978,.868,"After L2Relative",22*scale,false,31);
  Text(.022,.79,Form("R = 0.4 PF jets, WTA; |#eta_{reco}| < 1.6; p_{T}^{reco} #geq %.0f GeV; partial MC",recoMinimum),22*scale);
  Text(.978,.79,"q = p_{T}^{reco}/p_{T}^{gen}",22*scale,false,31);
  const bool sameQuantity=curves[0]->quantity==curves[1]->quantity;
  const auto common=Range(curves,curves[0]->quantity=="sigma");
  for(int i=0;i<columns;++i) {
    auto range=sameQuantity?common:Range({curves[i]},curves[i]->quantity=="sigma");
    Panel(canvas,*curves[i],i,columns,range);
  }
  canvas.cd();Text(.022,.033,title+"; Gaussian fit: 0.5 < q < 1.5",22*scale);
  canvas.Modified();canvas.Update();
  const auto path=out+"/"+stem+".pdf";
  Check(gSystem->AccessPathName(path.c_str()),"Refusing PDF overwrite");
  canvas.SaveAs(path.c_str());
  numerical.cd();canvas.Write(stem.c_str());
}
}
void drawBlueResponseRows(const char* sourceFile,const char* outputDirectory) {
  using namespace BlueResponseRows;
  gROOT->SetBatch(true);TH1::AddDirectory(false);TStyle previous(*gStyle);
  const std::string out=outputDirectory;
  Check(!gSystem->AccessPathName(out.c_str()),"Prepare the new output directory with blue_rows.py");
  Check(gSystem->AccessPathName((out+"/numerical.root").c_str()),"Refusing numerical overwrite");
  std::unique_ptr<TFile> input(TFile::Open(sourceFile,"READ"));
  Check(input&&!input->IsZombie(),"Cannot open saved fit graphs");
  std::unique_ptr<TFile> numerical(TFile::Open((out+"/numerical.root").c_str(),"CREATE"));
  Check(numerical&&!numerical->IsZombie(),"Cannot create output ROOT file");
  numerical->cd();TNamed("source_file",sourceFile).Write();
  TNamed("definition","Existing Gaussian response mu and sigma, not sigma/mu. Saved fit graphs only: NO_REFITS. Unchanged errors, point order and selection. Straight blue lines join adjacent valid native bins only.").Write();
  auto* originals=numerical->mkdir("source_graphs");auto* blue=numerical->mkdir("blue_graphs");
  std::ofstream csv(out+"/graph_points.csv"),audit(out+"/invariance.csv");
  csv<<std::setprecision(17);
  csv<<"source_object,point,x,y,x_error_low,x_error_high,y_error_low,y_error_high\n";
  audit<<"source_object,points,clone,style,ROOT_roundtrip\n";
  std::vector<Curve> curves;
  const std::vector<std::pair<std::string,std::string>> channels={
    {"OO_C0_30","0#minus30%"},{"OO_C30_50","30#minus50%"},{"OO_C50_90","50#minus90%"},
    {"OO_C90_100","90#minus100%"},{"OO_integrated_0_100","OO integrated 0#minus100%"},{"pp_inclusive","pp"}};
  for(const auto& channel:channels)for(const std::string coordinate:{"pt","eta"})for(const std::string quantity:{"mu","sigma"}) {
    Curve c;c.channel=channel.first;c.label=channel.second;c.quantity=quantity;c.coordinate=coordinate;
    c.key=c.channel+"/"+c.channel+"_"+quantity+"_"+coordinate;
    auto* source=dynamic_cast<TGraph*>(input->Get(c.key.c_str()));
    Check(source,"Missing graph "+c.key);const auto before=State(*source);
    c.graph.reset(static_cast<TGraph*>(source->Clone()));
    Check(before==State(*c.graph),"Clone altered graph numbers");
    originals->cd();c.graph->Write((c.channel+"_"+quantity+"_"+coordinate).c_str());
    c.graph->SetLineColor(TColor::GetColor("#0072B2"));c.graph->SetMarkerColor(c.graph->GetLineColor());
    c.graph->SetMarkerStyle(20);c.graph->SetLineWidth(2);
    Check(before==State(*c.graph),"Style altered graph numbers");
    blue->cd();c.graph->Write();auto* stored=dynamic_cast<TGraph*>(blue->Get(c.graph->GetName()));
    Check(stored&&before==State(*stored)&&before==State(*source),"Output changed graph numbers");
    for(int i=0;i<source->GetN();++i)csv<<c.key<<','<<i<<','<<source->GetPointX(i)<<','<<source->GetPointY(i)<<','
      <<source->GetErrorXlow(i)<<','<<source->GetErrorXhigh(i)<<','<<source->GetErrorYlow(i)<<','<<source->GetErrorYhigh(i)<<'\n';
    audit<<c.key<<','<<source->GetN()<<",PASS,PASS,PASS\n";curves.push_back(std::move(c));
  }
  auto get=[&](const std::string& channel,const std::string& quantity,const std::string& coordinate)->Curve* {
    for(auto& curve:curves)if(curve.channel==channel&&curve.quantity==quantity&&curve.coordinate==coordinate)return &curve;
    throw std::runtime_error("Missing requested curve");
  };
  for(const std::string coordinate:{"pt","eta"}) {
    const std::string variable=coordinate=="pt"?"genPt":"recoEta";
    for(const std::string quantity:{"mu","sigma"}) {
      std::vector<Curve*> row;
      for(const std::string channel:{"OO_C90_100","OO_C50_90","OO_C30_50","OO_C0_30"})row.push_back(get(channel,quantity,coordinate));
      Sheet(row,"OO_"+std::string(quantity=="mu"?"JES_mean":"JER_sigma")+"_vs_"+variable+"_blue",
        quantity=="mu"?"Gaussian response mean":"Gaussian response width #sigma",
        "OO, #sqrt{s_{NN}} = 5.36 TeV; PYTHIA+HIJING",40,out,*numerical);
    }
    for(const std::string channel:{"pp_inclusive","OO_integrated_0_100"}) {
      auto* mu=get(channel,"mu",coordinate);auto* sigma=get(channel,"sigma",coordinate);
      // Two panels distinguish mean and width explicitly; actual population is in header.
      const std::string label=channel=="pp_inclusive"?"pp":"OO integrated 0#minus100%";
      const auto oldMu=mu->label,oldSigma=sigma->label;
      mu->label=label+": Gaussian mean";sigma->label=label+": Gaussian width";
      Sheet({mu,sigma},(channel=="pp_inclusive"?std::string("pp"):std::string("OO_integrated"))+"_JES_JER_vs_"+variable+"_blue",
        "Mean #mu and width #sigma",
        channel=="pp_inclusive"?"pp, #sqrt{s} = 5.36 TeV; PYTHIA":"OO, #sqrt{s_{NN}} = 5.36 TeV; PYTHIA+HIJING",
        channel=="pp_inclusive"?10:40,out,*numerical);
      mu->label=oldMu;sigma->label=oldSigma;
    }
  }
  numerical->Write();numerical->Close();previous.Copy(*gStyle);
  std::cout<<"NO_REFITS GRAPH_INVARIANCE_PASS 24 saved graphs\n";
}

