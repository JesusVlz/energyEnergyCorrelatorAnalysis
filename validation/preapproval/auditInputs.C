#include <TFile.h>
#include <TVectorT.h>
#include <TH1.h>
#include <TKey.h>
#include <TTree.h>
#include <fstream>
#include <iostream>
#include <string>
// Metadata and schema inspection only; no forest event loop.
void auditInputs(const char* list, const char* output) {
  std::ifstream in(list); std::ofstream out(output); std::string path;
  out << "path\tkey\tvalue\n";
  while(std::getline(in,path)) {
    if(path.empty()) continue;
    TFile file(path.c_str(),"READ");
    if(file.IsZombie() || file.TestBit(TFile::kRecovered)) {out<<path<<"\tstatus\tUNREADABLE\n";continue;}
    for(const char* key : {"DataType","McCorrelationType","MatchJets","CentralityBinEdges","JetPtBinEdgesEEC","MinJetPtCut","MinJetPtUnfoldingReco","MinJetPtUnfoldingTruth","WeightExponent","BackgroundMethods","Run3UsePpL1FastJet","MaxEventsPerFile"}) {
      auto* v=dynamic_cast<TVectorT<float>*>(file.Get((std::string("JCard/")+key).c_str()));
      out<<path<<'\t'<<key<<'\t';
      if(v) for(int i=v->GetLwb();i<=v->GetUpb();++i) out<<(*v)[i]<<' ';
      else out<<"MISSING";
      out<<'\n';
    }
    for(const char* key : {"hiEvtAnalyzer/HiTree","akCs4PFJetAnalyzer/t","ak4PFJetAnalyzer/t","HiGenParticleAna/hi","ppTrack/trackTree"}) {
      auto* t=dynamic_cast<TTree*>(file.Get(key)); if(!t)continue;
      out<<path<<'\t'<<key<<" entries\t"<<t->GetEntries()<<'\n';
      out<<path<<'\t'<<key<<" branches\t";
      for(auto* b:*t->GetListOfBranches())out<<b->GetName()<<' ';
      out<<'\n';
    }
    auto* reference=dynamic_cast<TH1*>(file.Get("trackPairEfficiencyCorrection_C0T0A0"));
    if(reference) {
      out<<path<<"\tPAIR_REFERENCE_ANGULAR_EDGES\t";
      for(int i=1;i<=reference->GetNbinsX()+1;++i)out<<reference->GetXaxis()->GetBinLowEdge(i)<<' ';
      out<<'\n';
    }
    out<<path<<"\tstatus\tMETADATA_READ_ONLY\n";
  }
}
