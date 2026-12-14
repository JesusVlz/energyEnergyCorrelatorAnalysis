#include "Run3IterationDiagnostics.h"
#include "Run3ResponsePlotTools.h"
#include <RooUnfoldResponse.h>
#include <TParameter.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMath.h>
#include <array>
#include <set>
#include <limits>
R__LOAD_LIBRARY(libRooUnfold)
R__LOAD_LIBRARY(plotting/DrawingClasses.so)
namespace {
struct IterationPoint {int split=0,iteration=0,jet=0,rank=0,deltaRank=0;double yield=0,l1=0,maxBias=0,legacy=0,legacyWindow=0,chi2=0,independentTruth=0,step=0,deltaChi2=0,deltaP=-1;std::vector<double> ratio;};
TMatrixD Matrix(const TH2D& h){TMatrixD out(h.GetNbinsX(),h.GetNbinsY());for(int i=0;i<out.GetNrows();++i)for(int j=0;j<out.GetNcols();++j)out(i,j)=h.GetBinContent(i+1,j+1);return out;}
std::vector<double> Counts(const TH1D& h,int offset,int n){std::vector<double> out(n);for(int i=0;i<n;++i)out[i]=h.GetBinContent(offset+i+1);return out;}
std::vector<double> Difference(const std::vector<double>& a,const std::vector<double>& b,int first,int last){std::vector<double> out;for(int i=first-1;i<last;++i)out.push_back(a[i]-b[i]);return out;}
void AxisEqual(const TAxis& a,const TAxis& b){Run3Iteration::Require(a.GetNbins()==b.GetNbins(),"Response axes differ");for(int i=1;i<=a.GetNbins()+1;++i)Run3Iteration::Require(Run3ResponsePlot::Near(a.GetBinLowEdge(i),b.GetBinLowEdge(i)),"Response axis edges differ");}
}
// N is scanned for the entire response; the three jet bins are diagnostics only.
// The explicit native-bin window reproduces Figure79's normalization, not a
// frozen final DATA window. Truth/cross-event covariance is not reconstructed.
void scanRun3UnfoldingIterations(const char* fileA,const char* fileB,const char* output,
 double centralityLow,double centralityHigh,int maximumIterations=20,int firstAngularBin=4,int lastAngularBin=27,double threshold=2.,int minimumIteration=1){
 using namespace Run3Iteration;using namespace Run3ResponsePlot;
 Require(minimumIteration>=1&&minimumIteration<maximumIterations&&maximumIterations<=60,"Bounded scan supports 2-60 iterations");Require(gSystem->AccessPathName(output),"Choose a new scan directory");
 gROOT->SetBatch(true);TH1::AddDirectory(false);
 Input a(fileA,output,centralityLow,centralityHigh,threshold,1),b(fileB,output,centralityLow,centralityHigh,threshold,1);
 Require(a.power==b.power,"Energy powers differ");
 for(auto* in:{&a,&b}){Require(Scalar(*in->file,"JetUncertainty")==0,"Iteration study requires nominal response, no JES/JER");Require(Scalar(*in->file,"BackgroundMethods")==0,"Historical auxiliary-cone covariance needs separate qualification");in->manager->SetLoadJetPtUnfoldingHistograms(true);in->manager->SetLoadJetPtUnfoldingCovariance(true);in->manager->SetCentralityBinRange(in->centrality,in->centrality);in->manager->SetTrackPtBinRangeEEC(in->track,in->track);in->manager->LoadProcessedHistograms();}
 auto get=[&](Input& in,int type)->TH1D*{return type==0?in.manager->GetHistogramJetPtUnfoldingMeasured(in.centrality,in.track):in.manager->GetHistogramJetPtUnfoldingTruth(in.centrality,in.track);};
 auto ma=Copy(get(a,0)),mb=Copy(get(b,0)),ta=Copy(get(a,1)),tb=Copy(get(b,1));auto ra=Copy(a.manager->GetHistogramJetPtUnfoldingResponse(a.centrality,a.track)),rb=Copy(b.manager->GetHistogramJetPtUnfoldingResponse(b.centrality,b.track));
 auto* ca=a.manager->GetHistogramJetPtUnfoldingCovariance(EECHistogramManager::kCovarianceMatrixMeasured,a.centrality,a.track);auto* cb=b.manager->GetHistogramJetPtUnfoldingCovariance(EECHistogramManager::kCovarianceMatrixMeasured,b.centrality,b.track);Require(ca&&cb,"Measured covariance missing");
 AxisEqual(*ca->GetXaxis(),*ma->GetXaxis());AxisEqual(*ca->GetYaxis(),*ma->GetXaxis());AxisEqual(*cb->GetXaxis(),*mb->GetXaxis());AxisEqual(*cb->GetYaxis(),*mb->GetXaxis());AxisEqual(*ma->GetXaxis(),*mb->GetXaxis());AxisEqual(*ta->GetXaxis(),*tb->GetXaxis());AxisEqual(*ma->GetXaxis(),*ra->GetXaxis());AxisEqual(*ta->GetXaxis(),*ra->GetYaxis());AxisEqual(*mb->GetXaxis(),*rb->GetXaxis());AxisEqual(*tb->GetXaxis(),*rb->GetYaxis());
 int nTruth=ta->GetNbinsX(),nMeasured=ma->GetNbinsX(),blocks=a.card->GetNJetPtBinsEEC();Require(blocks==b.card->GetNJetPtBinsEEC()&&nTruth%blocks==0,"Flat response layout differs");int nDr=nTruth/blocks;Require(nMeasured==nTruth,"Current scan requires common native reco/truth flattened axes");
 AxisEqual(*ma->GetXaxis(),*ta->GetXaxis());std::vector<double> edges(nDr+1);for(int i=0;i<=nDr;++i)edges[i]=ta->GetXaxis()->GetBinLowEdge(i+1);
 for(int j=0;j<blocks;++j)for(int i=0;i<=nDr;++i)Require(Near(ta->GetXaxis()->GetBinLowEdge(j*nDr+i+1)-ta->GetXaxis()->GetBinLowEdge(j*nDr+1),edges[i]-edges[0]),"Angular blocks are not repeated native bins");
 Require(firstAngularBin>=1&&lastAngularBin<=nDr&&firstAngularBin<=lastAngularBin,"Invalid explicit normalization bins");
 std::array<int,3> jets;for(int k=0;k<3;++k){double low=k==0?40:k==1?80:120,high=k==0?80:low+40;jets[k]=a.card->FindBinIndexJetPtEEC(low,high);Require(jets[k]>=0&&jets[k]==b.card->FindBinIndexJetPtEEC(low,high),"Reporting jet interval missing");}
 // Preserve flow objects as evidence. The existing response uses regular-bin
 // flow policy. Nonzero flows fail rather than silently deleting contributions.
 for(auto* h:{static_cast<TH1*>(ma.get()),static_cast<TH1*>(mb.get()),static_cast<TH1*>(ta.get()),static_cast<TH1*>(tb.get())})Require(h->GetBinContent(0)==0&&h->GetBinContent(h->GetNbinsX()+1)==0,"Nonzero marginal flow requires explicit treatment");
 for(auto* h:{ra.get(),rb.get()})for(int i=0;i<=h->GetNbinsX()+1;++i)for(int j=0;j<=h->GetNbinsY()+1;++j)if(i==0||j==0||i==h->GetNbinsX()+1||j==h->GetNbinsY()+1)Require(h->GetBinContent(i,j)==0,"Nonzero response flow requires explicit treatment");
 RooUnfoldResponse responseA(ma.get(),ta.get(),ra.get()),responseB(mb.get(),tb.get(),rb.get());
 TFile saved(TString(output)+"/scan.root","CREATE");Require(!saved.IsZombie(),"Cannot create scan output");
 TNamed("ResponseA",fileA).Write();TNamed("ResponseB",fileB).Write();TNamed("StatisticalScope","Fixed independent training response; stored measured covariance propagated; truth event covariance and measured/truth cross covariance unavailable; closure chi2 is diagnostic, not a formal p-value").Write();
 TNamed("AdjacentIterationScope","Same validation measurements in consecutive iterations: delta covariance=(J_N-J_previous)V(J_N-J_previous)^T after normalization; linearization using pinned RooUnfold3.0.5 protected measured derivative, tested against finite differences and Eunfold").Write();
 TNamed("SelectionStatus","DIAGNOSTICS_ONLY; no frozen DATA iteration choice").Write();TNamed("StudyWindow","Explicit native-bin Figure79 normalization reproduction; not a frozen final DATA normalization window").Write();TNamed("RefoldingStatus","Not used for selection: AN7.5.2 warns asymmetric support/fakes/misses invalidate naive refolding iteration criteria").Write();
 TParameter<int>("FirstAngularBin",firstAngularBin).Write();TParameter<int>("LastAngularBin",lastAngularBin).Write();TParameter<int>("MaximumIterations",maximumIterations).Write();TParameter<int>("MinimumIteration",minimumIteration).Write();TParameter<int>("EnergyPower",a.power).Write();TParameter<double>("TrackThreshold",threshold).Write();TParameter<double>("NormalizationLow",edges[firstAngularBin-1]).Write();TParameter<double>("NormalizationHigh",edges[lastAngularBin]).Write();TParameter<double>("CentralityLow",centralityLow).Write();TParameter<double>("CentralityHigh",centralityHigh).Write();
 a.card->Write(&saved);saved.cd();ca->Write("measuredCovarianceA");cb->Write("measuredCovarianceB");
 std::ofstream metrics((TString(output)+"/metrics.csv").Data()),residuals((TString(output)+"/residuals.csv").Data());metrics<<std::setprecision(17);residuals<<std::setprecision(17);
 metrics<<"split,iteration,jet_low,jet_high,raw_window_yield_ratio,shape_l1,shape_max_relative_bias,legacy_plot_chi2,legacy_same_window_chi2,normalized_cov_chi2,rank,independent_pair_truth_chi2,adjacent_shape_l1,adjacent_linear_chi2,adjacent_rank,adjacent_linear_p\n";
 residuals<<"split,iteration,jet_low,jet_high,dr_low,dr_high,in_study_window,truth_counts,unfolded_counts,truth_shape,unfolded_shape,ratio,support,normalized_unfolded_variance\n";
 std::vector<IterationPoint> points;
 for(int split=0;split<2;++split){auto* measured=split==0?mb.get():ma.get();auto* truth=split==0?tb.get():ta.get();auto* response=split==0?&responseA:&responseB;auto covariance=Matrix(split==0?*cb:*ca);Require(covariance.GetNrows()==nMeasured&&covariance.GetNcols()==nMeasured,"Measured covariance layout differs");
  std::array<TMatrixD,3> previousJacobian;std::array<std::vector<double>,3> previousShape;
  for(int iteration=minimumIteration;iteration<=maximumIterations;++iteration){
   Bayes unfold(response,measured,iteration);unfold.SetMeasuredCov(covariance);auto* unfolded=dynamic_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kCovariance));Require(unfolded,"Missing unfolded distribution");auto unfoldedCovariance=unfold.Eunfold(RooUnfolding::kCovariance);auto jacobian=unfold.MeasuredJacobian(nTruth,nMeasured);Require(unfoldedCovariance.GetNrows()==nTruth,"Eunfold is not truth-space covariance");
   saved.cd();unfolded->Write(Form("unfolded_split%d_N%d",split+1,iteration));
   for(int k=0;k<3;++k){int offset=jets[k]*nDr;auto u=Counts(*unfolded,offset,nDr),t=Counts(*truth,offset,nDr);auto blockCovariance=unfoldedCovariance.GetSub(offset,offset+nDr-1,offset,offset+nDr-1);TMatrixD truthPairCovariance(nDr,nDr);truthPairCovariance.Zero();for(int i=0;i<nDr;++i)truthPairCovariance(i,i)=std::pow(truth->GetBinError(offset+i+1),2);
    auto un=Normalize(u,edges,blockCovariance,firstAngularBin,lastAngularBin),tn=Normalize(t,edges,truthPairCovariance,firstAngularBin,lastAngularBin);auto derivativeBlock=jacobian.GetSub(offset,offset+nDr-1,0,nMeasured-1);auto normalizedJacobian=un.jacobian*derivativeBlock;
    auto check=Propagate(normalizedJacobian,covariance);for(int i=0;i<nDr;++i)Require(std::abs(check(i,i)-un.covariance(i,i))<=1.e-7*std::max(1.,std::abs(un.covariance(i,i))),"RooUnfold derivative and saved covariance disagree");
    IterationPoint point;point.split=split+1;point.iteration=iteration;point.jet=k;point.yield=un.integral/tn.integral;point.ratio.resize(nDr);
    auto difference=Difference(un.density,tn.density,firstAngularBin,lastAngularBin);auto cw=un.covariance.GetSub(firstAngularBin-1,lastAngularBin-1,firstAngularBin-1,lastAngularBin-1);auto chi=Chi2(difference,cw);point.chi2=chi.value;point.rank=chi.rank;auto tw=tn.covariance.GetSub(firstAngularBin-1,lastAngularBin-1,firstAngularBin-1,lastAngularBin-1);point.independentTruth=Chi2(difference,cw+tw).value;
    for(int i=0;i<nDr;++i){bool inWindow=i>=firstAngularBin-1&&i<lastAngularBin;bool support=t[i]>0;point.ratio[i]=support?un.density[i]/tn.density[i]:std::numeric_limits<double>::quiet_NaN();if(inWindow){Require(support,"Zero truth support in study window; do not omit this bin");point.l1+=std::abs(un.density[i]-tn.density[i])*(edges[i+1]-edges[i]);point.maxBias=std::max(point.maxBias,std::abs(point.ratio[i]-1.));if(iteration>minimumIteration)point.step+=std::abs(un.density[i]-previousShape[k][i])*(edges[i+1]-edges[i]);}
     double center=.5*(edges[i]+edges[i+1]);if(center>=.005&&center<=.45&&support){double variance=0;for(int j=0;j<nMeasured;++j)variance+=std::pow(jacobian(offset+i,j)*measured->GetBinError(j+1),2);variance/=std::pow(un.integral*(edges[i+1]-edges[i]),2);if(variance>0){double term=std::pow(un.density[i]-tn.density[i],2)/variance;point.legacy+=term;if(inWindow)point.legacyWindow+=term;}}
     residuals<<point.split<<','<<iteration<<','<<(k==0?40:k==1?80:120)<<','<<(k==0?80:k==1?120:160)<<','<<edges[i]<<','<<edges[i+1]<<','<<inWindow<<','<<t[i]<<','<<u[i]<<','<<tn.density[i]<<','<<un.density[i]<<','<<point.ratio[i]<<','<<support<<','<<un.covariance(i,i)<<'\n';
    }
    if(iteration>minimumIteration){auto delta=DifferenceCovariance(normalizedJacobian,previousJacobian[k],covariance);auto dw=delta.GetSub(firstAngularBin-1,lastAngularBin-1,firstAngularBin-1,lastAngularBin-1);auto dq=Chi2(Difference(un.density,previousShape[k],firstAngularBin,lastAngularBin),dw);point.deltaChi2=dq.value;point.deltaRank=dq.rank;point.deltaP=dq.rank?TMath::Prob(dq.value,dq.rank):-1;delta.Write(Form("adjacent_cov_split%d_J%d_N%d",split+1,k,iteration));}
    previousJacobian[k].ResizeTo(normalizedJacobian);previousJacobian[k]=normalizedJacobian;previousShape[k]=un.density;
    un.covariance.Write(Form("normalized_cov_split%d_J%d_N%d",split+1,k,iteration));blockCovariance.Write(Form("raw_cov_split%d_J%d_N%d",split+1,k,iteration));
    metrics<<point.split<<','<<iteration<<','<<(k==0?40:k==1?80:120)<<','<<(k==0?80:k==1?120:160)<<','<<point.yield<<','<<point.l1<<','<<point.maxBias<<','<<point.legacy<<','<<point.legacyWindow<<','<<point.chi2<<','<<point.rank<<','<<point.independentTruth<<','<<point.step<<','<<point.deltaChi2<<','<<point.deltaRank<<','<<point.deltaP<<'\n';points.push_back(point);
   }
   std::cout<<"SCAN "<<a.selection<<" split="<<split+1<<" iteration="<<iteration<<std::endl;
  }
 }
 std::ofstream summary((TString(output)+"/summary.csv").Data());summary<<std::setprecision(17)<<"iteration,legacy_plot_chi2_sum,normalized_cov_chi2_sum,independent_pair_truth_chi2_sum,shape_l1_mean,worst_shape_l1,worst_adjacent_shape_l1,worst_relative_bias\n";
 std::array<double,4> bestValues;bestValues.fill(std::numeric_limits<double>::infinity());std::array<int,4> bestIterations{};
 for(int n=minimumIteration;n<=maximumIterations;++n){double legacy=0,cov=0,independent=0,l1=0,worst=0,step=0,bias=0;for(auto& p:points)if(p.iteration==n){legacy+=p.legacy;cov+=p.chi2;independent+=p.independentTruth;l1+=p.l1/6;worst=std::max(worst,p.l1);step=std::max(step,p.step);bias=std::max(bias,p.maxBias);}summary<<n<<','<<legacy<<','<<cov<<','<<independent<<','<<l1<<','<<worst<<','<<step<<','<<bias<<'\n';std::array<double,4> values{legacy,cov,independent,l1};for(int i=0;i<4;++i)if(values[i]<bestValues[i]){bestValues[i]=values[i];bestIterations[i]=n;}}
 for(int i=0;i<4;++i)TParameter<int>(Form("DiagnosticMinimum_%s",std::array<const char*,4>{"LegacyChi2","NormalizedCovChi2","IndependentPairTruthChi2","MeanL1"}[i]),bestIterations[i]).Write();
 // Draw source-style ratios with all departures visible; new plots are separate.
 for(int k=0;k<3;++k){double ymin=1,ymax=1;for(auto& p:points)if(p.jet==k)for(int i=firstAngularBin-1;i<lastAngularBin;++i){ymin=std::min(ymin,p.ratio[i]);ymax=std::max(ymax,p.ratio[i]);}double margin=.08*std::max(.05,ymax-ymin);TH1D frame(Unique(),"",nDr,edges.data());frame.SetMinimum(ymin-margin);frame.SetMaximum(ymax+margin);frame.GetXaxis()->SetRangeUser(edges[firstAngularBin-1],edges[lastAngularBin]);auto& drawer=Drawer(false,true,false,false);drawer.DrawHistogram(&frame,"#Deltar","Normalized unfolded / validation truth","");Header(a.selection,Form("reciprocal A/B; jet p_{T} %d-%d GeV; no clipped ratios",k==0?40:k==1?80:120,k==0?80:k==1?120:160));
  std::vector<std::unique_ptr<TGraph>> graphs;TLegend legend(.55,.62,.94,.83);legend.SetBorderSize(0);legend.SetTextSize(.025);
  for(int split:{1,2})for(int n:std::set<int>{1,2,3,4,5,8,12,20,24,28,32,36,maximumIterations}){if(n<minimumIteration||n>maximumIterations)continue;auto it=std::find_if(points.begin(),points.end(),[&](const IterationPoint& p){return p.split==split&&p.iteration==n&&p.jet==k;});std::vector<double> x,y;for(int i=firstAngularBin-1;i<lastAngularBin;++i){x.push_back(.5*(edges[i]+edges[i+1]));y.push_back(it->ratio[i]);}auto graph=std::make_unique<TGraph>(x.size(),x.data(),y.data());graph->SetLineColor(n==1?kGray+2:n==2?kBlue:n==3?kGreen+2:n==4?kOrange+7:n==5?kMagenta:n==8?kRed:n==12?kCyan+2:kBlack);graph->SetLineStyle(split==1?1:2);graph->Draw("L SAME");if(split==1)legend.AddEntry(graph.get(),Form("N=%d",n),"l");graphs.push_back(std::move(graph));}legend.SetNColumns(2);legend.Draw();auto* canvas=gPad->GetCanvas();canvas->Print(Form("%s/closure_J%d.pdf",output,k));canvas->Print(Form("%s/closure_J%d.png",output,k));saved.cd();canvas->Write(Form("closure_J%d",k));delete canvas;
 }
 saved.Close();std::cout<<"DIAGNOSTIC_MINIMA legacy,cov,independentTruth,L1: ";for(auto n:bestIterations)std::cout<<n<<' ';std::cout<<std::endl;
}
