#include "Run3ResponsePlotTools.h"
#include <TGraph.h>
#include <TLegend.h>
#include <sstream>
R__LOAD_LIBRARY(plotting/DrawingClasses.so)
// Render stored native scan numbers; no new unfolding or statistical estimate.
void drawRun3IterationScan(const char* directory,const char* label,const char* suffix=""){
 using namespace Run3ResponsePlot;gROOT->SetBatch(true);TH1::AddDirectory(false);
 std::ifstream input(TString(directory)+"/summary.csv");Require(bool(input),"Scan summary missing");std::string line;std::getline(input,line);std::vector<std::vector<double>> columns(8);
 while(std::getline(input,line)){std::stringstream row(line);std::string value;int i=0;while(std::getline(row,value,',')){Require(i<8,"Unexpected scan CSV");columns[i++].push_back(std::stod(value));}Require(i==8,"Incomplete scan row");}
 Require(columns[0].size()>=2,"No iteration scan");TString tag=TString(suffix).Length()?TString("_")+suffix:"";TString rootName=TString(directory)+"/iteration_metrics"+tag+".root";Require(gSystem->AccessPathName(rootName),"Metric plot output exists");TFile saved(rootName,"CREATE");TNamed("InputSummary",(TString(directory)+"/summary.csv").Data()).Write();TNamed("Status","Diagnostic curves; no calibrated closure p-value or frozen iteration choice").Write();
 const std::vector<std::vector<int>> selected{{1,2,3},{4,5},{6}};const char* names[]={"scores","shape_distance","adjacent_change"};const char* ytitle[]={"Diagnostic #chi^{2} sum (six split / jet-bin cases)","Unit-area L1 difference from validation truth","Largest adjacent-iteration shape L1 change"};const char* legendText[]={"","Legacy plot score","Normalized stored-covariance score","Independent truth-Sumw2 sensitivity","Mean across folds and reporting bins","Largest fold / reporting-bin difference","Largest fold / reporting-bin change"};
 for(int plot=0;plot<3;++plot){double high=0,low=std::numeric_limits<double>::infinity();for(int column:selected[plot])for(size_t i=plot==2?1:0;i<columns[0].size();++i){high=std::max(high,columns[column][i]);if(columns[column][i]>0)low=std::min(low,columns[column][i]);}TH1D frame(Unique(),"",columns[0].size(),columns[0].front()-.5,columns[0].back()+.5);frame.SetMinimum(plot==0?low*.7:0);frame.SetMaximum(high*1.2);auto& drawer=Drawer(false,false,plot==0,false);drawer.DrawHistogram(&frame,"Number of iterations",ytitle[plot],"");Header(label,plot==0?"Scores use different covariance assumptions; no formal closure p-values":"Both reciprocal folds; 40-80, 80-120 and 120-160 GeV");
  TLegend legend(.28,plot==0?.67:.20,.94,plot==0?.83:.34);legend.SetFillStyle(0);legend.SetTextSize(.022);legend.SetBorderSize(0);std::vector<std::unique_ptr<TGraph>> graphs;int color=0;
  for(int column:selected[plot]){size_t offset=plot==2?1:0;auto graph=std::make_unique<TGraph>(columns[0].size()-offset,columns[0].data()+offset,columns[column].data()+offset);graph->SetLineColor(color==0?kBlack:color==1?kBlue:kRed);graph->SetMarkerColor(graph->GetLineColor());graph->SetMarkerStyle(20+color);graph->SetMarkerSize(.65);graph->Draw("LP SAME");legend.AddEntry(graph.get(),legendText[column],"lp");graphs.push_back(std::move(graph));++color;}legend.Draw();auto* canvas=gPad->GetCanvas();canvas->Print(Form("%s/%s%s.pdf",directory,names[plot],tag.Data()));canvas->Print(Form("%s/%s%s.png",directory,names[plot],tag.Data()));saved.cd();canvas->Write(names[plot]);delete canvas;
 }
 saved.Close();
}
