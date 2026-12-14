#include <TFile.h>
#include <TH1D.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TKey.h>
#include <TSystem.h>
#include <memory>
#include <string>
#include <stdexcept>
#include <cmath>
// Call with the exact saved nominal files or with the explicitly coherent source
// variations. The same pp reference generates the off-diagonal centrality blocks.
void formRun3Ratio(TString ooFile,TString ppFile,TString output){
 if(!gSystem->AccessPathName(output))throw std::runtime_error("Ratio output already exists");
 TFile oo(ooFile),pp(ppFile);if(oo.IsZombie()||pp.IsZombie())throw std::runtime_error("Missing saved OO/pp result");
 for(const char* key:{"NormalizationLow","NormalizationHigh"}){
  auto* a=dynamic_cast<TParameter<double>*>(oo.Get(key));auto* b=dynamic_cast<TParameter<double>*>(pp.Get(key));if(!a||!b||a->GetVal()!=b->GetVal())throw std::invalid_argument("OO/pp normalization windows differ");}
 TFile result(output,"CREATE");for(const char* key:{"NormalizationLow","NormalizationHigh"})oo.Get(key)->Write(key);TNamed("OOInput",ooFile.Data()).Write();TNamed("ppInput",ppFile.Data()).Write();TNamed("CovarianceStatus","Shared pp reference propagated across OO centralities; OO cross-centrality event/donor correlations unavailable, assumed independent for this explicit approximation").Write();
 for(int power:{1,2})for(double low:{40.,80.,120.}){
  const double high=low==40?80:low+40;TString suffix=Form("_J%.0f_%.0f_T2_n%d",low,high,power);
  auto* reference=dynamic_cast<TH1D*>(pp.Get("eec_C0"+suffix));if(!reference)continue;
  auto* vp=dynamic_cast<TMatrixD*>(pp.Get("eec_C0"+suffix+"_cov"));if(!vp)throw std::runtime_error("Missing pp covariance");const int n=reference->GetNbinsX();
  TH1D* numerator[3];TMatrixD* vo[3];int nc=0;
  for(int c=0;c<3;++c){numerator[c]=dynamic_cast<TH1D*>(oo.Get(Form("eec_C%d",c)+suffix));vo[c]=dynamic_cast<TMatrixD*>(oo.Get(Form("eec_C%d",c)+suffix+"_cov"));if(numerator[c]&&vo[c])++nc;}
  if(nc!=3)throw std::runtime_error("Missing requested OO centralities");TMatrixD covariance(n*3,n*3);covariance.Zero();
  for(int c=0;c<3;++c){
   if(numerator[c]->GetNbinsX()!=n)throw std::invalid_argument("Native angular bins differ");
   auto ratio=std::unique_ptr<TH1D>((TH1D*)numerator[c]->Clone(Form("ratio_C%d",c)+suffix));ratio->Reset();
   for(int i=0;i<n;++i){double den=reference->GetBinContent(i+1);if(!(den>0))throw std::runtime_error("Unsupported/nonpositive pp denominator; explicit support mask required");
    if(std::abs(reference->GetXaxis()->GetBinLowEdge(i+1)-numerator[c]->GetXaxis()->GetBinLowEdge(i+1))>1e-8)throw std::invalid_argument("Native angular bins differ");ratio->SetBinContent(i+1,numerator[c]->GetBinContent(i+1)/den);
    for(int d=0;d<3;++d)for(int j=0;j<n;++j){double q=reference->GetBinContent(j+1);if(!(q>0))throw std::runtime_error("Unsupported pp denominator");covariance(c*n+i,d*n+j)=(c==d?(*vo[c])(i,j)/(den*q):0)+numerator[c]->GetBinContent(i+1)*numerator[d]->GetBinContent(j+1)*(*vp)(i,j)/(den*den*q*q);}
    ratio->SetBinError(i+1,std::sqrt(std::max(0.,covariance(c*n+i,c*n+i))));
   }
   result.cd();ratio->Write();
  }
  result.cd();covariance.Write("ratio_cov_shared_pp"+suffix);
 }
 result.Close();
}
