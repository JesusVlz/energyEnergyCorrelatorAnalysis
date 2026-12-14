#include "drawTrackingJussi.C"
#include <TVectorT.h>

// User-requested weighted-yield and coarser-bin revision; no event division.
namespace TrackingJussiRaw {
using namespace TrackingJussi;
std::vector<double> Card(TFile& f,const std::string& name){
  auto* o=f.Get(("JCard/"+name).c_str());Require(o,"Missing JCard "+name);
  std::vector<double> v;
  if(auto* a=dynamic_cast<TVectorT<float>*>(o))for(int i=0;i<a->GetNrows();++i)v.push_back(a->GetMatrixArray()[i]);
  else if(auto* a=dynamic_cast<TVectorT<double>*>(o))for(int i=0;i<a->GetNrows();++i)v.push_back(a->GetMatrixArray()[i]);
  else Require(false,"Unknown JCard vector class for "+name);
  return v;
}
int Interval(const std::vector<double>& edges,double low,double high){
  for(unsigned i=0;i+1<edges.size();++i)if(edges[i]==low&&edges[i+1]==high)return int(i);
  throw std::runtime_error("Required physical interval is not in saved card");
}
using Native = std::map<std::string,std::vector<std::unique_ptr<TH1D>>>;
bool Close(double a,double b){return std::abs(a-b)<=1e-12*std::max({1.,std::abs(a),std::abs(b)});}
std::unique_ptr<TH1D> Group(const TH1D& source,int factor,const std::string& name,const std::string& id,const char* role,std::ofstream& qa){
  const int n=source.GetNbinsX();Require(factor>0&&n%factor==0,"Grouping must cover every native bin");
  Require(source.GetSumw2N()==n+2,"Native Sumw2 is required");
  std::vector<double> edges;for(int b=1;b<=n+1;b+=factor)edges.push_back(source.GetXaxis()->GetBinLowEdge(b));
  auto h=std::make_unique<TH1D>(name.c_str(),source.GetTitle(),n/factor,edges.data());h->SetDirectory(nullptr);h->Sumw2();
  h->GetXaxis()->SetTitle(source.GetXaxis()->GetTitle());
  double input=0,output=0,maxContentDelta=0,maxVarianceDelta=0;
  for(int b=1;b<=n;++b)input+=source.GetBinContent(b)*source.GetBinWidth(b);
  for(int g=1;g<=n/factor;++g){
    double weighted=0,var=0;
    for(int j=0;j<factor;++j){int b=(g-1)*factor+j+1;double w=source.GetBinWidth(b);
      weighted+=source.GetBinContent(b)*w;var+=source.GetSumw2()->At(b)*w*w;
    }
    const double width=h->GetBinWidth(g),y=weighted/width,variance=var/(width*width);
    h->SetBinContent(g,y);h->GetSumw2()->SetAt(variance,g);
    Require(Close(h->GetBinContent(g)*width,weighted),"Grouped weighted yield changed");
    Require(Close(h->GetSumw2()->At(g)*width*width,var),"Grouped Sumw2 changed");
    maxContentDelta=std::max(maxContentDelta,std::abs(h->GetBinContent(g)*width-weighted));
    maxVarianceDelta=std::max(maxVarianceDelta,std::abs(h->GetSumw2()->At(g)*width*width-var));
    output+=h->GetBinContent(g)*width;
  }
  // Flow bins have no finite physical interval; retain their native values as
  // opaque diagnostics rather than assigning a new width to them.
  for(int nativeBin:{0,n+1}){int b=nativeBin==0?0:n/factor+1;
    h->SetBinContent(b,source.GetBinContent(nativeBin));h->GetSumw2()->SetAt(source.GetSumw2()->At(nativeBin),b);
    Require(h->GetBinContent(b)==source.GetBinContent(nativeBin)&&h->GetBinError(b)==source.GetBinError(nativeBin),"Flow values/errors changed");
  }
  h->SetEntries(source.GetEntries());Require(Close(input,output),"Regular weighted-yield integral changed during grouping");
  qa<<id<<'\t'<<role<<'\t'<<factor<<'\t'<<n<<'\t'<<n/factor<<'\t'<<input<<'\t'<<output<<'\t'<<maxContentDelta<<'\t'<<maxVarianceDelta<<"\t1\n";
  return h;
}
Data Load(TFile& rr,TFile& rg,const std::string& rrPath,const std::string& rgPath,const std::string& kind,int low,int high,bool pp,Native& native,std::ofstream& qa){
  Data d;d.pp=pp;d.low=low;d.high=high;d.kind=kind;d.yieldDensity=true;d.compactRatio=true;d.legendTextSize=35;
  d.id=pp?"pp_"+kind:"OO_C"+std::to_string(low)+"_"+std::to_string(high)+"_"+kind;
  Require(Card(rr,"DataType")==std::vector<double>{pp?12.:10.}&&Card(rg,"DataType")==std::vector<double>{pp?12.:10.},"Wrong simulation system");
  Require(Card(rr,"McCorrelationType")==std::vector<double>{0.}&&Card(rg,"McCorrelationType")==std::vector<double>{1.},"Need RecoReco numerator and RecoGen denominator");
  auto rrEdges=Card(rr,"CentralityBinEdges"),rgEdges=Card(rg,"CentralityBinEdges");Require(rrEdges==rgEdges,"Centrality cards differ");
  int c=pp?0:Interval(rrEdges,low,high);
  auto ptEdges=Card(rr,"TrackPtBinEdges");Require(ptEdges==Card(rg,"TrackPtBinEdges"),"Angular pT slices differ");
  int t=Interval(ptEdges,2,3);Require(t==2,"Expected native T2 for exact2--3GeV slice");
  const std::string variable=kind.substr(5),suffix="_C"+std::to_string(c)+(kind=="trackPt"?"":"T"+std::to_string(t));
  const std::string key="track/track"+variable+suffix,rawKey="trackUncorrected/trackUncorrected"+variable+suffix;
  auto& source=native[d.id];source.push_back(Hist(rg,key));source.push_back(Hist(rr,key));source.push_back(Hist(rr,rawKey));
  SameBins(*source[0],*source[1]);SameBins(*source[0],*source[2]);
  const int factor=kind=="trackPt"?10:2;
  Require(source[0]->GetNbinsX()==(kind=="trackPt"?500:(kind=="trackEta"?50:64)),"Native track binning changed");
  d.gen=Group(*source[0],factor,"generated",d.id,"generated",qa);
  d.reco=Group(*source[1],factor,"reconstructed_corrected",d.id,"reconstructed_corrected",qa);
  d.raw=Group(*source[2],factor,"reconstructed_uncorrected",d.id,"reconstructed_uncorrected",qa);
  Ratio(*d.reco,*d.gen,d.ratio,d.valid,"corrected_over_gen");Ratio(*d.raw,*d.gen,d.rawRatio,d.rawValid,"uncorrected_over_gen");
  ValidateGraph(*d.gen,*d.valid,*d.ratio);ValidateGraph(*d.gen,*d.rawValid,*d.rawRatio);
  d.source="reco="+rrPath+"::"+key+"; raw="+rrPath+"::"+rawKey+"; gen="+rgPath+"::"+key;
  d.provenance=d.source+"; weighted yield densities without event-count division; native grouping factor="+std::to_string(factor)+"; exact angular2--3GeV slice; native flows preserved opaque; matching aggregate coverage does not prove event-ID equality";
  d.uncertainty="Native histogram Sumw2 aggregated in each coarse density bin; independent-histogram Reco/Gen propagation; no event-count normalization and no event-level covariance supplied";
  d.before=Snapshot(d);return d;
}
}
void drawTrackingJussiRaw(const char* archiveDirectory,const char* ooRecoFile,const char* ooGenFile,const char* ppRecoFile,const char* ppGenFile,const char* outputDirectory,const char* panelDirectory){
  using namespace TrackingJussi;using namespace TrackingJussiRaw;
  gROOT->SetBatch(true);TH1::AddDirectory(false);TStyle previous(*gStyle);gStyle->SetOptStat(0);
  const std::string out=outputDirectory,panels=panelDirectory;
  std::ofstream rebin(out+"/qa/rebin_checks.tsv");Require(bool(rebin),"Cannot create grouping audit");rebin<<std::setprecision(17);
  rebin<<"dataset\trole\tfactor\tinput_bins\toutput_bins\tsource_weighted_integral\tgrouped_weighted_integral\tmax_group_content_delta\tmax_group_variance_delta\tflow_preserved\n";
  TFile ooRR(ooRecoFile,"READ"),ooRG(ooGenFile,"READ"),ppRR(ppRecoFile,"READ"),ppRG(ppGenFile,"READ");
  Require(!ooRR.IsZombie()&&!ooRG.IsZombie()&&!ppRR.IsZombie()&&!ppRG.IsZombie(),"Cannot read saved track projections");
  Native native;std::vector<Data> data;data.reserve(21);
  const std::vector<std::string> kinds={"trackPt","trackEta","trackPhi"};
  for(auto bounds:{std::make_pair(0,30),std::make_pair(30,50),std::make_pair(50,90)}){
    for(const auto& kind:kinds)data.push_back(Load(ooRR,ooRG,ooRecoFile,ooGenFile,kind,bounds.first,bounds.second,false,native,rebin));
    for(const std::string kind:{"EEC_J40-80_T2","EEC_J80-120_T2","EEC_J120-160_T2"}){
      auto d=Archive(archiveDirectory,bounds.first,bounds.second,kind);d.compactRatio=true;d.legendTextSize=35;data.push_back(std::move(d));
    }
  }
  for(const auto& kind:kinds)data.push_back(Load(ppRR,ppRG,ppRecoFile,ppGenFile,kind,-1,-1,true,native,rebin));
  std::ofstream ranges(out+"/qa/display_ranges.csv"),checks(out+"/qa/numerical_checks.tsv"),objects(out+"/provenance/source_objects.tsv"),hist(out+"/numerical/histograms.csv"),ratio(out+"/numerical/ratios.csv");
  for(auto* file:{&ranges,&checks,&objects,&hist,&ratio}){Require(bool(*file),"Cannot create numerical exports");*file<<std::setprecision(17);}
  ranges<<"dataset,view,x_min,x_max,y_min,y_max,ratio_min,ratio_max,log_x,log_y,numeric_clipping_full,empty_zero_bins_on_log_y\n";
  checks<<"dataset\tstatus\tdisplay_bins\tcorrected_ratio_points\tuncorrected_ratio_points\tgen_nonpositive_populated\treco_nonpositive_populated\traw_nonpositive_populated\tnormalizer\tscale\n";
  objects<<"dataset\tsource\tchannel\tapplied_scale\tfixed_normalizer\tratio_source\n";
  hist<<"dataset,bin,flow,low,high,gen,gen_error,reco,reco_error,uncorrected,uncorrected_error,gen_sumw2,reco_sumw2,uncorrected_sumw2\n";
  ratio<<"dataset,bin,low,high,ratio,ratio_error,valid,uncorrected_ratio,uncorrected_ratio_error,uncorrected_valid,x,x_error\n";
  TFile numerical((out+"/numerical/numerical.root").c_str(),"CREATE");Require(!numerical.IsZombie(),"Refusing numerical overwrite");
  numerical.cd();TNamed("normalization","User requested weighted yield densities without event-count division. Only bin-width density grouping is applied. Ratios rebuilt after grouping. EEC archive remains on original common raw scale.").Write();
  TNamed("display_label_correction","Owner-confirmed PYTHIA+HIJING OO5.36TeV; source provenance/keys read-only").Write();
  auto* nativeDir=numerical.mkdir("native_source");const char* roles[]={"generated","reconstructed_corrected","reconstructed_uncorrected"};
  std::map<std::string,std::vector<double>> nativeStates;
  for(auto& item:native){auto* dir=nativeDir->mkdir(item.first.c_str());dir->cd();
    for(int i=0;i<3;++i){item.second[i]->Write(roles[i]);nativeStates[item.first+"/"+roles[i]]=State(*item.second[i]);}
  }
  for(auto& d:data){
    std::vector<Data*> group;for(auto& other:data)if(other.kind==d.kind&&other.pp==d.pp)group.push_back(&other);
    Draw(d,Bounds(group,false),panels+"/"+d.id+".pdf",false,ranges);
    if(d.eec)Draw(d,Bounds(group,true),panels+"/"+d.id+"_zoom.pdf",true,ranges);
    Export(d,numerical,hist,ratio,objects,checks);
  }
  numerical.Write();numerical.Close();TFile readback((out+"/numerical/numerical.root").c_str(),"READ");Require(!readback.IsZombie(),"Cannot read grouped exports");
  int objectsChecked=0;
  for(auto& d:data){Require(Snapshot(d)==d.before,"Drawing/export changed grouped values");
    for(const auto& item:d.before){auto* o=readback.Get((d.id+"/"+item.first).c_str());Require(o,"Missing grouped readback object");
      auto state=o->InheritsFrom("TH1")?State(*dynamic_cast<TH1*>(o)):State(*dynamic_cast<TGraphErrors*>(o));Require(state==item.second,"Grouped readback differs");++objectsChecked;
    }
  }
  for(const auto& item:nativeStates){auto* h=dynamic_cast<TH1D*>(readback.Get(("native_source/"+item.first).c_str()));Require(h&&State(*h)==item.second,"Native source export changed");++objectsChecked;}
  for(auto* file:{&ranges,&checks,&objects,&hist,&ratio,&rebin}){file->flush();Require(bool(*file),"Numerical export failed");}
  previous.Copy(*gStyle);
  std::cout<<"TRACKING_JUSSI_RAW_PASS DATASETS="<<data.size()<<" NUMERIC_OBJECTS="<<objectsChecked<<" GROUPED_SINGLE_TRACKS=12 NO_EVENT_DIVISION NO_FITS\n";
}
