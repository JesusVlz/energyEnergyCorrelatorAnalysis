#include "../../src/EECAnalyzer.h"
#include <TFile.h>
#include <THnSparse.h>
#include <TMatrixDSymEigen.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <limits>
#include <stdexcept>
#include <vector>
void require(bool ok,const char* what){if(!ok)throw std::runtime_error(what);}
void check(const char* path,int bins,const char* output){
  ConfigurationCard card(path);
  EECAnalyzer analyzer({},&card,1,-1);
  auto* h=analyzer.fHistograms;
  require(h && h->fhJetPtUnfoldingCovariance,"Missing native covariance");
  auto* jets=h->fhEnergyEnergyCorrelator->GetAxis(1);
  auto* flat=h->fhUnfoldingMeasured->GetAxis(0);
  require(h->fhJetPtUnfoldingMeasured->GetAxis(0)->GetNbins()==bins,"Wrong one-dimensional jet response bins");
  require(jets->GetNbins()==bins && flat->GetNbins()==32*bins,"Wrong native jet/flattened dimensions");
  for(auto* axis:{h->fhUnfoldingResponse->GetAxis(0),h->fhUnfoldingResponse->GetAxis(1),
                  h->fhJetPtUnfoldingCovariance->GetAxis(0),h->fhJetPtUnfoldingCovariance->GetAxis(1)}){
    require(axis->GetNbins()==32*bins,"Wrong response/covariance dimension");
    for(int i=1;i<=32*bins+1;++i)require(std::abs(axis->GetBinLowEdge(i)-flat->GetBinLowEdge(i))<1e-10,"Inconsistent flattened edge");
  }
  const double dr=flat->GetBinCenter(17),stride=2*card.Get("JetRadius");
  const auto probe=[&](double pt,int block){
    double mapped=analyzer.TransformToUnfoldingAxis(dr,pt);
    require(std::abs(mapped-(dr+block*stride))<1e-10,"Boundary flattening mismatch");
    require(flat->FindFixBin(mapped)==block*32+17,"Wrong flattened bin");
  };
  for(int i=0;i<=bins;++i){
    const double edge=jets->GetBinLowEdge(i+1);
    if(i<bins){probe(edge,i);probe(std::nextafter(edge,std::numeric_limits<double>::infinity()),i);}
    if(i>0)probe(std::nextafter(edge,-std::numeric_limits<double>::infinity()),i-1);
  }
  if(bins==11){
    const double want[]={5,10,20,30,40,80,120,160,200,300,500,5020};
    for(int i=0;i<12;++i)require(jets->GetBinLowEdge(i+1)==want[i],"Wrong exact physical jet edge");
  }
  auto* covariance=h->fhJetPtUnfoldingCovariance;
  std::vector<double> coordinates(covariance->GetNdimensions());
  for(int i=0;i<covariance->GetNdimensions();++i)coordinates[i]=covariance->GetAxis(i)->GetBinCenter(1);
  const double positions[]={flat->GetBinCenter(1),flat->GetBinCenter(32*bins)},weights[]={2,3};
  for(int i=0;i<2;++i)for(int j=0;j<2;++j){coordinates[0]=positions[i];coordinates[1]=positions[j];covariance->Fill(coordinates.data(),weights[i]*weights[j]);}
  {TFile f(output,"RECREATE");covariance->Write("covariance");}
  {TFile f(output,"READ");auto* saved=dynamic_cast<THnSparse*>(f.Get("covariance"));require(saved,"Cannot read covariance");
    require(saved->GetAxis(0)->GetNbins()==32*bins,"Serialized covariance truncated");
    for(int i=0;i<2;++i)for(int j=0;j<2;++j){coordinates[0]=positions[i];coordinates[1]=positions[j];auto index=saved->GetBin(coordinates.data(),false);require(index>=0 && saved->GetBinContent(index)==weights[i]*weights[j],"Covariance outer product did not round-trip");}}
  // Regression for the observed PSD failure: a rank-one outer product with
  // decimal components is PSD in double but indefinite after float storage.
  const bool precise=card.HasKey("DoublePrecisionCovariance") && card.Get("DoublePrecisionCovariance")==1;
  require(precise ? dynamic_cast<THnSparseD*>(covariance)!=nullptr : dynamic_cast<THnSparseF*>(covariance)!=nullptr,"Wrong configured covariance storage type");
  covariance->Reset();
  const double v[]={1.,1.0003};
  for(int repeat=0;repeat<2;++repeat)for(int i=0;i<2;++i)for(int j=0;j<2;++j){
    coordinates[0]=positions[i];coordinates[1]=positions[j];covariance->Fill(coordinates.data(),v[i]*v[j]);
  }
  {TFile f(output,"RECREATE");covariance->Write("covariance");}
  {TFile f(output,"READ");auto* saved=dynamic_cast<THnSparse*>(f.Get("covariance"));require(saved,"Cannot read precision fixture");
    require(precise ? dynamic_cast<THnSparseD*>(saved)!=nullptr : dynamic_cast<THnSparseF*>(saved)!=nullptr,"Storage type changed during serialization");
    TMatrixDSym matrix(2);
    for(int i=0;i<2;++i)for(int j=0;j<2;++j){coordinates[0]=positions[i];coordinates[1]=positions[j];matrix(i,j)=saved->GetBinContent(saved->GetBin(coordinates.data(),false));
      if(precise)require(std::abs(matrix(i,j)-2*v[i]*v[j])<1e-14,"Double covariance lost precision");}
    TMatrixDSymEigen eigen(matrix);auto values=eigen.GetEigenValues();double smallest=std::min(values[0],values[1]);
    require(precise ? smallest>=-matrix(1,1)*1e-8 : smallest < -matrix(1,1)*1e-8,"PSD precision regression did not distinguish float and double");
  }
  coordinates[0]=positions[0];coordinates[1]=positions[0];
  for(int repeat=0;repeat<1024;++repeat)covariance->Fill(coordinates.data(),std::ldexp(1.,-30));
  require(covariance->GetBinContent(covariance->GetBin(coordinates.data(),false))==(precise ? 2.+std::ldexp(1.,-20) : 2.),"Small second moments lost in double accumulation");
  std::cout<<"PASS covariance storage/PSD/accumulation regression: "<<(precise ? "double" : "historical float")<<"\n";
  if(bins==11){
    Run3JetQA qa(&card);
    qa.Fill(15,12,3,15,2,true,true,true,{12,15},.25,TMath::Pi());
    qa.Fill(15,12,3,15,7,true,true,false,{12,15},.25,.4); // Whole-event veto rejects even an otherwise passing jet.
    qa.Fill(15,12,3,15,5,false,true,true,{12,15},.5,.6);
    qa.FillVeto(15,true,{{.25,.4}});qa.FillVeto(45,false,{{.5,.6}});
    {TFile f(output,"RECREATE");qa.Write();}
    {TFile f(output,"READ");auto* eta=dynamic_cast<TH3D*>(f.Get("run3JetQA/selectedJetEtaWeighted"));
      require(eta && eta->GetEntries()==1 && eta->Integral()==2,"Eta QA did not retain precisely final-selected jets");
      require(eta->GetYaxis()->GetNbins()==11 && eta->GetYaxis()->GetBinLowEdge(4)==30,"Eta QA jet boundaries differ");
      auto* phi=dynamic_cast<TH3D*>(f.Get("run3JetQA/selectedJetPhiWeighted"));require(phi && phi->Integral()==2,"Phi +pi endpoint overflowed");
      auto* counts=dynamic_cast<TH3D*>(f.Get("run3JetQA/selectionPtCounts"));
      require(counts && counts->GetYaxis()->GetNbins()==7,"Independent veto stage absent");
      auto* events=dynamic_cast<TH2D*>(f.Get("run3JetQA/signalVetoEventsActivity"));
      require(events && events->GetBinContent(1,2)==1 && events->GetBinContent(3,3)==1,"Activity-resolved event denominator lost");}
    std::cout<<"PASS final-selected eta/phi booking and physical-activity veto denominators\n";
  }
  std::cout<<"PASS native booking/boundaries/covariance serialization: "<<bins<<" jet bins, "<<32*bins<<" flattened bins\n";
}
void checkExportStrings(const char* base,const char* output){
  std::ifstream input(base);std::ostringstream content;content<<input.rdbuf();
  const std::string cardPath=std::string(output)+".input";
  {std::ofstream card(cardPath);card<<content.str()<<"\nPairExportFile /tmp/native-export.jsonl\nPairExportNamespace test_namespace\n";}
  ConfigurationCard card(cardPath.c_str());
  {TFile f(output,"RECREATE");card.WriteCard(&f);}
  {TFile f(output,"READ");auto* path=dynamic_cast<TObjString*>(f.Get("JCard/PairExportFileString"));
    auto* ns=dynamic_cast<TObjString*>(f.Get("JCard/PairExportNamespaceString"));
    require(path && path->GetString()=="/tmp/native-export.jsonl","Pair export path metadata missing");
    require(ns && ns->GetString()=="test_namespace","Pair export namespace metadata missing");}
  std::cout<<"PASS native pair-export string metadata round trip\n";
}
int main(int argc,char** argv){try{require(argc==4,"Usage: CHECK extended-card historical-card scratch-root");check(argv[1],11,argv[3]);check(argv[2],10,argv[3]);checkExportStrings(argv[1],argv[3]);std::cout<<"Software fixture only; accepted-domain tests do not establish guard sufficiency or full event covariance.\n";}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
