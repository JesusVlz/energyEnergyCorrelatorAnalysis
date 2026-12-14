// Local execution/payload checks; this is not a physics closure test.
#include <TFile.h>
#include <TDirectory.h>
#include <TKey.h>
#include <TObjString.h>
#include <TVectorT.h>
#include <TH1.h>
#include <TH2.h>
#include <THnBase.h>
#include <TAxis.h>
#include <TSystem.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace EEC_DirectPilot {
void require(bool ok,const std::string& why) { if(!ok) throw std::runtime_error(why); }
std::string env(const char* key) {
  const char* value=std::getenv(key); require(value && *value,std::string("Missing environment: ")+key); return value;
}
std::string quote(const std::string& s) {
  std::ostringstream out; out << '"';
  for(unsigned char c:s) {
    if(c=='"' || c=='\\') out << '\\' << c;
    else if(c<32) out << "\\u" << std::hex << std::setw(4) << std::setfill('0') << int(c) << std::dec;
    else out << c;
  }
  return out.str()+'"';
}
void save(const std::string& path,const std::string& text) {
  const std::string temporary=path+".tmp";
  std::ofstream out(temporary); require(bool(out),"Cannot open QC report");
  out << text << '\n'; out.close(); require(bool(out),"Cannot write QC report");
  require(std::rename(temporary.c_str(),path.c_str())==0,"Cannot publish QC report");
}
void card(TFile* f,const char* key,const std::vector<double>& expected) {
  auto* object=f->Get((std::string("JCard/")+key).c_str());
  auto* vf=dynamic_cast<TVectorT<float>*>(object);
  auto* vd=dynamic_cast<TVectorT<double>*>(object);
  require(vf || vd,std::string("Missing/wrong persisted card: ")+key);
  const int n=vf?vf->GetNrows():vd->GetNrows();
  require(n==int(expected.size()),std::string("Wrong persisted card size: ")+key);
  for(int i=0;i<n;++i) {
    const double value=vf?double((*vf)[vf->GetLwb()+i]):(*vd)[vd->GetLwb()+i];
    require(std::isfinite(value) && std::abs(value-expected[i])<1e-9,std::string("Unexpected persisted card: ")+key);
  }
}
void axis(const TAxis* a,const std::vector<double>& edges,const std::string& label) {
  require(a && a->GetNbins()+1==int(edges.size()),"Unexpected axis size: "+label);
  for(int i=0;i<int(edges.size());++i)
    require(std::abs(a->GetBinLowEdge(i+1)-edges[i])<1e-9,"Unexpected axis edge: "+label);
}
void finite(TDirectory* directory,Long64_t& histograms,Long64_t& cells) {
  TIter next(directory->GetListOfKeys());
  while(auto* key=dynamic_cast<TKey*>(next())) {
    std::unique_ptr<TObject> object(key->ReadObj()); require(bool(object),"Unreadable output object");
    if(auto* child=dynamic_cast<TDirectory*>(object.get())) finite(child,histograms,cells);
    else if(auto* h=dynamic_cast<TH1*>(object.get())) {
      ++histograms;
      for(int i=0;i<h->GetNcells();++i) {
        require(std::isfinite(h->GetBinContent(i)) && std::isfinite(h->GetBinError(i)),"Nonfinite histogram: "+std::string(h->GetName())); ++cells;
      }
    } else if(auto* h=dynamic_cast<THnBase*>(object.get())) {
      ++histograms;
      for(Long64_t i=0;i<h->GetNbins();++i) {
        require(std::isfinite(h->GetBinContent(i)) && std::isfinite(h->GetBinError(i)),"Nonfinite sparse histogram: "+std::string(h->GetName())); ++cells;
      }
    }
  }
}
}

void check_direct_pilot() {
  using namespace EEC_DirectPilot;
  std::string report="direct-pilot/output-qc.json";
  try {
    if(const char* supplied=std::getenv("EEC_DIRECT_REPORT")) report=supplied;
    const std::string pairPath=env("EEC_DIRECT_PAIR_PATH"),pairSHA=env("EEC_DIRECT_PAIR_SHA256");
    const Long64_t expected=std::stoll(env("EEC_DIRECT_FOREST_ENTRIES"));
    const char* fileCountEnv=std::getenv("EEC_PILOT_EXPECTED_FILES");
    const Long64_t expectedFiles=fileCountEnv?std::stoll(fileCountEnv):1;
    const char* executionModeEnv=std::getenv("EEC_PILOT_EXECUTION_MODE");
    const std::string executionMode=executionModeEnv?executionModeEnv:"direct_single_forest";
    require(expected>0 && expectedFiles>0,"Nonpositive forest entry/file count");
    std::ifstream ids("signal_ids.tsv"); require(bool(ids),"Missing probe signal identities");
    std::set<std::tuple<unsigned long long,unsigned long long,unsigned long long>> unique;
    std::string line;
    while(std::getline(ids,line)) {
      if(line.empty() || line[0]=='#') continue;
      std::istringstream row(line); unsigned long long run,lumi,event; std::string extra;
      require(bool(row>>run>>lumi>>event) && !(row>>extra) && run>0 && lumi>0,"Malformed signal identity");
      require(unique.emplace(run,lumi,event).second,"Duplicate physical signal identity");
    }
    require(ids.eof() && Long64_t(unique.size())==expected,"Signal IDs differ from full forest entries");
    std::unique_ptr<TFile> f(TFile::Open("histograms.partial.root","READ"));
    require(f && !f->IsZombie() && !f->TestBit(TFile::kRecovered),"Invalid native pilot output");
    Long64_t histogramCount=0,finiteCells=0; finite(f.get(),histogramCount,finiteCells);
    card(f.get(),"DataType",{9}); card(f.get(),"McCorrelationType",{0});
    card(f.get(),"MinJetPtCut",{40}); card(f.get(),"MaxJetPtCut",{200});
    card(f.get(),"JetPtBinEdgesEEC",{40,80,120,160,200});
    card(f.get(),"FirstUnfoldedJetPtBin",{0}); card(f.get(),"LastUnfoldedJetPtBin",{3});
    card(f.get(),"CentralityBinEdges",{0,30,50,90});
    card(f.get(),"MinPairTrackPt",{2}); card(f.get(),"MaxEventsPerFile",{0});
    card(f.get(),"DisableTrackPairEfficiencyCorrection",{0}); card(f.get(),"WeightExponent",{1,2});
    auto* path=dynamic_cast<TObjString*>(f->Get("JCard/Run3TrackPairCorrectionFileString"));
    require(path && pairPath==path->String().Data(),"Persisted pair payload path mismatch");
    auto* selection=dynamic_cast<TObjString*>(f->Get("JCard/Run3TrackSelectionString"));
    require(selection && selection->String()=="Nominal","Persisted track selection mismatch");
    auto* coverage=dynamic_cast<TH2*>(f->Get("eventQA/eventCoverage"));
    require(coverage && coverage->GetNbinsY()==4,"Missing native raw event coverage counter");
    const double rawRead=coverage->Integral(0,coverage->GetNbinsX()+1,1,1);
    const double afterPtHatAndCentrality=coverage->Integral(0,coverage->GetNbinsX()+1,2,2);
    const double selectedEvents=coverage->Integral(0,coverage->GetNbinsX()+1,4,4);
    require(rawRead==double(expected),"Native raw coverage differs from full forest entries");
    // Legacy nEvents/All is filled after the pThat and centrality cuts.
    auto* events=dynamic_cast<TH1*>(f->Get("nEvents"));
    require(events && events->GetBinContent(1)==afterPtHatAndCentrality,"Legacy All counter differs from post-pThat/centrality coverage");
    require(afterPtHatAndCentrality<=rawRead && selectedEvents<=afterPtHatAndCentrality,"Inconsistent native event-coverage stages");
    auto* input=dynamic_cast<TH1*>(f->Get("eventQA/inputStatus"));
    require(input && input->GetBinContent(1)==double(expectedFiles) && input->GetBinContent(2)==0,"Input was truncated or opened-file count differs from expected");
    auto* jets=dynamic_cast<TH1*>(f->Get("eventQA/jetExposure"));
    require(jets && jets->GetEntries()>0,"No selected jet exposure");
    axis(jets->GetXaxis(),{40,80,120,160,200},"selected jet exposure");
    require(jets->GetBinContent(0)==0 && jets->GetBinError(0)==0,"Selected jets below 40 GeV");
    auto* eec=dynamic_cast<THnBase*>(f->Get("energyEnergyCorrelator"));
    auto* usage=dynamic_cast<THnBase*>(f->Get("run3PairCorrectionUsage"));
    require(eec && eec->GetNdimensions()==7 && eec->GetEntries()>0,"Missing or empty EEC histogram");
    require(usage && usage->GetNdimensions()==8 && usage->GetEntries()>0,"Enabled pair correction has no usage entries");
    axis(eec->GetAxis(1),{40,80,120,160,200},"EEC jet pT");
    axis(usage->GetAxis(1),{40,80,120,160,200},"pair usage jet pT");
    axis(eec->GetAxis(3),{0,30,50,90},"EEC centrality");
    require(eec->GetAxis(6)->GetNbins()==2 && usage->GetAxis(7)->GetNbins()==3,"Unexpected energy-weight/lookup-kind axis");
    std::array<double,2> signalEEC{{0,0}},signalUsage{{0,0}},absoluteEEC{{0,0}};
    std::array<double,5> kindWeights{{0,0,0,0,0}},kindContained{{0,0,0,0,0}},kindIntersecting{{0,0,0,0,0}};
    std::array<Long64_t,5> kindCells{{0,0,0,0,0}};
    double eecJetOverflow=0; int coordinate[8];
    for(Long64_t i=0;i<eec->GetNbins();++i) {
      const double value=eec->GetBinContent(i,coordinate);
      require(coordinate[1]!=0 || (value==0 && eec->GetBinError(i)==0),"EEC contains jets below 40 GeV");
      if(coordinate[1]==5) eecJetOverflow+=value;
      if(coordinate[4]==1 && coordinate[6]>=1 && coordinate[6]<=2) {
        signalEEC[coordinate[6]-1]+=value; absoluteEEC[coordinate[6]-1]+=std::abs(value);
      }
    }
    for(Long64_t i=0;i<usage->GetNbins();++i) {
      const double value=usage->GetBinContent(i,coordinate);
      const int k=coordinate[7]; require(k>=0 && k<=4,"Impossible lookup-kind coordinate");
      kindWeights[k]+=value; ++kindCells[k];
      if(coordinate[4]==1 && coordinate[6]>=1 && coordinate[6]<=2) signalUsage[coordinate[6]-1]+=value;
      const auto* dr=usage->GetAxis(0);
      const bool regular=coordinate[0]>=1 && coordinate[0]<=dr->GetNbins() && coordinate[1]>=1 && coordinate[1]<=4 && coordinate[3]>=1 && coordinate[3]<=3;
      if(regular) {
        const double lo=dr->GetBinLowEdge(coordinate[0]),hi=dr->GetBinUpEdge(coordinate[0]);
        if(lo>=.008 && hi<=.4) kindContained[k]+=value;
        if(lo<.4 && hi>.008) kindIntersecting[k]+=value;
      }
    }
    for(int w=0;w<2;++w) {
      require(signalEEC[w]>0 && signalUsage[w]>0,"No signal EEC or pair usage for an energy weight");
      require(std::abs(signalEEC[w]-signalUsage[w])<=1e-4*std::max(1.,absoluteEEC[w]),"Signal EEC and pair usage disagree beyond float accumulation tolerance");
    }
    std::ostringstream out; out << std::setprecision(17);
    out << "{\"status\":\"PASS\",\"execution_mode\":" << quote(executionMode)
        << ",\"expected_files\":" << expectedFiles << ",\"opened_files\":" << input->GetBinContent(1)
        << ",\"physics_closure\":\"NOT_ASSESSED\",\"pair_payload_path\":" << quote(pairPath)
        << ",\"pair_payload_sha256_checked_by_runner\":" << quote(pairSHA) << ",\"forest_entries\":" << expected
        << ",\"unique_signal_ids\":" << unique.size() << ",\"native_read_events\":" << rawRead
        << ",\"legacy_all_after_pthat_and_centrality\":" << events->GetBinContent(1)
        << ",\"selected_events\":" << selectedEvents
        << ",\"raw_counter_source\":\"eventQA/eventCoverage; all X including flows, first Y bin\""
        << ",\"finite_histograms_checked\":" << histogramCount << ",\"finite_cells_checked\":" << finiteCells
        << ",\"selected_jet_entries\":" << jets->GetEntries() << ",\"selected_jet_weights\":[";
    for(int b=0;b<=5;++b) { if(b)out<<','; out<<jets->GetBinContent(b); }
    out << "],\"selected_jet_weight_order\":\"underflow,40-80,80-120,120-160,160-200,overflow\",\"eec_jet_overflow_weight\":" << eecJetOverflow
        << ",\"exact_200_GeV_boundary\":\"framework accepts exactly200; histogram stores it in overflow\",\"signal_eec_by_weight\":[" << signalEEC[0] << ',' << signalEEC[1]
        << "],\"signal_pair_usage_by_weight\":[" << signalUsage[0] << ',' << signalUsage[1] << "],\"lookup_kind_order\":[\"underflow_unknown\",\"jet\",\"inclusive_fallback\",\"explicit_inclusive\",\"overflow_unknown\"],\"lookup_kind_allocated_cells\":[";
    for(int k=0;k<5;++k) { if(k)out<<','; out<<kindCells[k]; }
    out << "],\"lookup_kind_eec_weight_all\":[";
    for(int k=0;k<5;++k) { if(k)out<<','; out<<kindWeights[k]; }
    out << "],\"lookup_kind_eec_weight_contained_dr_0p008_0p4\":[";
    for(int k=0;k<5;++k) { if(k)out<<','; out<<kindContained[k]; }
    out << "],\"lookup_kind_eec_weight_intersecting_dr_0p008_0p4\":[";
    for(int k=0;k<5;++k) { if(k)out<<','; out<<kindIntersecting[k]; }
    out << "],\"lookup_flow_policy\":\"reported with angular boundary context; no blanket zero-flow claim\"}";
    save(report,out.str());
    std::cout << "DIRECT_OUTPUT_QC_PASS full_forest_events=" << expected << " selected_jet_entries=" << jets->GetEntries() << '\n';
    gSystem->Exit(0);
  } catch(const std::exception& error) {
    try { save(report,"{\"status\":\"FAIL\",\"error\":"+quote(error.what())+"}"); } catch(...) {}
    std::cerr << error.what() << '\n'; gSystem->Exit(76);
  }
}
