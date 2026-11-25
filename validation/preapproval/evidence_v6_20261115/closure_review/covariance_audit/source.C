// Histogram-only audit; no covariance modification or solver fallback.
#include "Run3ResponsePlotTools.h"
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
void auditRun3UnfoldingSupport(const char* foldA,const char* foldB,const char* output,double low,double high){
 using namespace Run3ResponsePlot;Input a(foldA,output,low,high,2,1),b(foldB,output,low,high,2,1);Input* inputs[]={&a,&b};
 std::ofstream csv(std::string(output)+"/covariance_audit.csv");csv<<std::setprecision(17)<<"fold,jet_index,jet_low,jet_high,max_abs_entry,min_eigenvalue,min_eigenvalue_over_scale,negative_modes,untrained_heldout_measured_bins\n";
 for(int s=0;s<2;++s){auto& in=*inputs[s];auto* cov=in.manager->GetHistogramJetPtUnfoldingCovariance(0,in.centrality,in.track);Require(cov,"Missing native covariance");auto* tm=in.manager->GetHistogramJetPtUnfoldingMeasured(in.centrality,in.track);auto& held=*inputs[1-s];auto* hm=held.manager->GetHistogramJetPtUnfoldingMeasured(held.centrality,held.track);int blocks=in.card->GetNJetPtBinsEEC(),width=cov->GetNbinsX()/blocks;
  for(int j=0;j<blocks;++j){TMatrixDSym matrix(width);double scale=0;int unsupported=0;for(int x=0;x<width;++x){if(hm->GetBinContent(j*width+x+1)>0&&tm->GetBinContent(j*width+x+1)<=0)++unsupported;for(int y=0;y<width;++y){matrix(x,y)=cov->GetBinContent(j*width+x+1,j*width+y+1);scale=std::max(scale,std::abs(matrix(x,y)));}}
   TMatrixDSymEigen eigen(matrix);const auto& values=eigen.GetEigenValues();double minimum=0;int negative=0;for(int i=0;i<width;++i){minimum=std::min(minimum,values[i]);if(values[i]<0)++negative;}
   csv<<(s?'B':'A')<<','<<j<<','<<in.card->GetLowBinBorderJetPtEEC(j)<<','<<in.card->GetHighBinBorderJetPtEEC(j)<<','<<scale<<','<<minimum<<','<<(scale?minimum/scale:0)<<','<<negative<<','<<unsupported<<'\n';
  }
 }
}
