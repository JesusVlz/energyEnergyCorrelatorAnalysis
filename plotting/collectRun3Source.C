#include <TFile.h>
#include <TH1D.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TKey.h>
#include <TSystem.h>
#include <TParameter.h>
#include <fstream>
#include <vector>
#include <memory>
#include <regex>
#include <algorithm>
#include <cmath>
#include <stdexcept>
// LIST contains saved final source variations in order: up/down, or replicas.
// Does not combine unsupported sources or substitute an envelope for a spread.
void collectRun3Source(TString nominalFile,TString listFile,TString source,TString kind,TString output){
 if(!gSystem->AccessPathName(output))throw std::runtime_error("Source output already exists");
 if(kind!="updown"&&kind!="replicas")throw std::invalid_argument("Expected updown or replicas");
 TFile nominal(nominalFile);if(nominal.IsZombie())throw std::runtime_error("Missing nominal result");
 std::ifstream list(listFile.Data());if(!list)throw std::runtime_error("Missing final-variation list");
 std::vector<std::unique_ptr<TFile>> files;std::string line;
 while(std::getline(list,line)){if(line.empty()||line[0]=='#')continue;files.emplace_back(TFile::Open(line.c_str(),"READ"));if(!files.back()||files.back()->IsZombie())throw std::runtime_error("Missing final variation: "+line);}
 if((kind=="updown"&&files.size()!=2)||(kind=="replicas"&&files.size()<2))throw std::invalid_argument("Insufficient source variations");
 for(const char* bound:{"NormalizationLow","NormalizationHigh"}){
  auto* reference=dynamic_cast<TParameter<double>*>(nominal.Get(bound));if(!reference)throw std::runtime_error("Missing nominal normalization window");
  for(const auto& varied:files){auto* value=dynamic_cast<TParameter<double>*>(varied->Get(bound));if(!value||std::abs(value->GetVal()-reference->GetVal())>1e-12)throw std::runtime_error("Variation normalization window differs");}
 }
 TFile result(output,"CREATE");TNamed("Source",source.Data()).Write();TNamed("SourcePrescription",kind=="updown"?"signed shifts and asymmetric envelope relative to saved nominal":"sample standard deviation/covariance of final processed replicas; data fixed by response-replica provenance").Write();TNamed("NominalInput",nominalFile.Data()).Write();TNamed("VariationList",listFile.Data()).Write();
 TIter next(nominal.GetListOfKeys());int count=0;
 const std::regex observable("(eec|ratio)_C[0-9]+_J[0-9]+_[0-9]+_T2_n[12]");
 while(auto* key=dynamic_cast<TKey*>(next())){
  std::string name=key->GetName();if(!std::regex_match(name,observable))continue;
  auto* h=dynamic_cast<TH1D*>(nominal.Get(name.c_str()));if(!h)continue;int n=h->GetNbinsX();std::vector<std::vector<double>> shifts(files.size(),std::vector<double>(n));
  std::vector<double> mean(n,0);for(size_t v=0;v<files.size();++v){auto* varied=dynamic_cast<TH1D*>(files[v]->Get(name.c_str()));if(!varied||varied->GetNbinsX()!=n)throw std::runtime_error("Missing or incompatible variation "+name);
   for(int edge=1;edge<=n+1;++edge)if(std::abs(h->GetXaxis()->GetBinLowEdge(edge)-varied->GetXaxis()->GetBinLowEdge(edge))>1e-8)throw std::invalid_argument("Variation native angular bins differ");
   for(int i=0;i<n;++i){shifts[v][i]=varied->GetBinContent(i+1)-h->GetBinContent(i+1);if(!std::isfinite(shifts[v][i]))throw std::runtime_error("Nonfinite source shift");mean[i]+=shifts[v][i]/files.size();}
   auto signedShift=std::unique_ptr<TH1D>((TH1D*)h->Clone(Form("%s_shift_%zu",name.c_str(),v)));signedShift->Reset();for(int i=0;i<n;++i)signedShift->SetBinContent(i+1,shifts[v][i]);result.cd();signedShift->Write();
  }
  auto high=std::unique_ptr<TH1D>((TH1D*)h->Clone((name+"_upper").c_str()));auto low=std::unique_ptr<TH1D>((TH1D*)h->Clone((name+"_lower").c_str()));high->Reset();low->Reset();
  if(kind=="replicas"){
   TMatrixD covariance(n,n);covariance.Zero();for(int i=0;i<n;++i)for(int j=0;j<n;++j)for(const auto& v:shifts)covariance(i,j)+=(v[i]-mean[i])*(v[j]-mean[j])/(files.size()-1);
   for(int i=0;i<n;++i){double sd=std::sqrt(std::max(0.,covariance(i,i)));high->SetBinContent(i+1,sd);low->SetBinContent(i+1,-sd);}result.cd();covariance.Write((name+"_source_cov").c_str());
  }else for(int i=0;i<n;++i){high->SetBinContent(i+1,std::max({0.,shifts[0][i],shifts[1][i]}));low->SetBinContent(i+1,std::min({0.,shifts[0][i],shifts[1][i]}));}
  result.cd();high->Write();low->Write();++count;
 }
 if(count==0)throw std::runtime_error("No final observable found");result.Close();
}
