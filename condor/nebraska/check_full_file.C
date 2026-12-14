#include <TFile.h>
#include <TH2.h>
#include <TSystem.h>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>

void check_full_file(const char* path, Long64_t expected) {
  try {
    std::unique_ptr<TFile> f(TFile::Open(path,"READ"));
    if(!f || f->IsZombie() || f->TestBit(TFile::kRecovered) || expected<=0)
      throw std::runtime_error("Invalid full-file output or expected event count");
    auto* coverage=dynamic_cast<TH2*>(f->Get("eventQA/eventCoverage"));
    if(!coverage || coverage->GetNbinsY()<4) throw std::runtime_error("Missing event coverage QA");
    const double read=coverage->Integral(0,coverage->GetNbinsX()+1,1,1);
    const double selected=coverage->Integral(0,coverage->GetNbinsX()+1,4,4);
    if(read!=expected) throw std::runtime_error("Processed event count differs from full forest");
    std::ofstream report("full-file-qc.json");
    report << "{\"status\":\"PASS\",\"read_events\":" << static_cast<Long64_t>(read)
           << ",\"expected_events\":" << expected << ",\"selected_events\":" << selected << "}\n";
    report.close();
    if(!report) throw std::runtime_error("Cannot write full-file QA report");
    std::cout << "FULL_FILE_PASS read=" << read << " selected=" << selected << '\n';
    gSystem->Exit(0);
  } catch(const std::exception& e) { std::cerr << e.what() << '\n'; gSystem->Exit(76); }
}
