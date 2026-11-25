#include "studyRun3JetPtClosure.C"
// Shapes are serialized by the existing study_math.normalize implementation.
void plotRun3EECIterationSpectra(const char* input,const char* output,const char* label,int jet,double low,double high){
  TFile file(input,"READ");Run3ResponsePlot::Require(!file.IsZombie(),"Missing completed scan");
  for(int split=1;split<=2;++split){
    auto* truth=dynamic_cast<TH1D*>(file.Get(Form("eec_truth_split%d_jet%d",split,jet)));
    auto* measured=dynamic_cast<TH1D*>(file.Get(Form("eec_measured_split%d_jet%d",split,jet)));
    Run3ResponsePlot::Require(truth&&measured,"Missing normalized input shapes");
    std::vector<TH1D*> curves{measured};std::vector<std::string> labels{"Reconstructed jets + generator particles"};
    for(int k=1;k<=5;++k){auto* h=dynamic_cast<TH1D*>(file.Get(Form("eec_unfolded_split%d_k%d_jet%d",split,k,jet)));Run3ResponsePlot::Require(h,"Missing unfolded shape");curves.push_back(h);labels.push_back(Form("Unfolded, %d iterations",k));}
    truth->GetXaxis()->SetRangeUser(.008,.39);
    Run3Closure::Compare(*truth,curves,labels,std::string(output)+Form("_split%d",split),label,Form("%.0f#minus%.0f GeV; split %d; unit-area diagnostic",low,high,split),"#Deltar","Normalized EEC","Ratio to truth",true,.008,.39);
  }
}
