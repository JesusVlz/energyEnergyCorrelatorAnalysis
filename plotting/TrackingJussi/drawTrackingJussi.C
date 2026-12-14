#include "TrackingJussiStyle.h"
#include <TFile.h>
#include <TNamed.h>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

namespace TrackingJussi {
const double NaN=std::numeric_limits<double>::quiet_NaN();
struct Data {
  std::string id,kind,source,provenance,uncertainty;
  int low=-1,high=-1,jetLow=0,jetHigh=0;
  bool pp=false,eec=false,yieldDensity=false,compactRatio=false;
  double scale=1.,normalizer=0.,legendTextSize=39.;
  std::unique_ptr<TH1D> gen,reco,raw,valid,rawValid;
  std::unique_ptr<TGraphErrors> ratio,rawRatio;
  std::map<std::string,std::vector<double>> before;
};
struct Ranges {double xmin=0,xmax=0,ymin=0,ymax=0,rmin=0,rmax=2;bool logY=false,logX=false;};
std::unique_ptr<TH1D> Hist(TFile& f,const std::string& key){
  auto* h=dynamic_cast<TH1D*>(f.Get(key.c_str()));Require(h,"Missing histogram "+key);
  auto p=std::unique_ptr<TH1D>(static_cast<TH1D*>(h->Clone()));p->SetDirectory(nullptr);
  Require(State(*p)==State(*h),"Clone changed histogram "+key);return p;
}
std::unique_ptr<TGraphErrors> Graph(TFile& f,const std::string& key){
  auto* g=dynamic_cast<TGraphErrors*>(f.Get(key.c_str()));Require(g,"Missing graph "+key);
  auto p=std::unique_ptr<TGraphErrors>(static_cast<TGraphErrors*>(g->Clone()));
  Require(State(*p)==State(*g),"Clone changed graph "+key);return p;
}
std::map<std::string,std::vector<double>> Snapshot(const Data& d){
  std::map<std::string,std::vector<double>> s;
  s["generated"]=State(*d.gen);s["reconstructed_corrected"]=State(*d.reco);
  s["corrected_over_gen_valid"]=State(*d.valid);s["corrected_over_gen"]=State(*d.ratio);
  if(d.raw){s["reconstructed_uncorrected"]=State(*d.raw);s["uncorrected_over_gen_valid"]=State(*d.rawValid);s["uncorrected_over_gen"]=State(*d.rawRatio);}
  return s;
}
void SameBins(const TH1& a,const TH1& b){
  Require(a.GetNbinsX()==b.GetNbinsX(),"Histogram bin counts differ");
  for(int i=1;i<=a.GetNbinsX();++i)Require(a.GetXaxis()->GetBinLowEdge(i)==b.GetXaxis()->GetBinLowEdge(i)
    &&a.GetXaxis()->GetBinUpEdge(i)==b.GetXaxis()->GetBinUpEdge(i),"Histogram edges differ");
}
void ValidateGraph(const TH1D& h,const TH1D& valid,const TGraphErrors& g){
  SameBins(h,valid);int n=0;
  for(int i=1;i<=h.GetNbinsX();++i)if(valid.GetBinContent(i)>0){
    Require(n<g.GetN(),"Mask has more bins than graph");
    Require(std::abs(g.GetPointX(n)-h.GetBinCenter(i))<1e-12,"Graph/mask bin ordering differs");
    Require(std::isfinite(g.GetPointY(n))&&std::isfinite(g.GetErrorY(n)),"Nonfinite valid ratio");++n;
  }
  Require(n==g.GetN(),"Graph has unsupported mask points");
}
void Ratio(const TH1D& numerator,const TH1D& denominator,std::unique_ptr<TGraphErrors>& graph,std::unique_ptr<TH1D>& valid,const char* name){
  SameBins(numerator,denominator);graph=std::make_unique<TGraphErrors>();graph->SetName(name);
  valid.reset(static_cast<TH1D*>(denominator.Clone((std::string(name)+"_valid").c_str())));valid->SetDirectory(nullptr);valid->Reset();
  for(int b=1;b<=denominator.GetNbinsX();++b){
    double d=denominator.GetBinContent(b),n=numerator.GetBinContent(b);
    if(!(d>0&&std::isfinite(d)&&std::isfinite(n)))continue;
    double y=n/d,e=std::hypot(numerator.GetBinError(b)/d,y*denominator.GetBinError(b)/d);
    Require(std::isfinite(e),"Nonfinite pp independent-histogram error");
    int k=graph->GetN();graph->SetPoint(k,denominator.GetBinCenter(b),y);graph->SetPointError(k,denominator.GetBinWidth(b)/2,e);
    valid->SetBinContent(b,1);valid->SetBinError(b,0);
  }
}
Data Archive(const std::string& base,int low,int high,const std::string& kind){
  Data d;d.low=low;d.high=high;d.kind=kind;d.eec=kind.rfind("EEC",0)==0;
  d.id="OO_C"+std::to_string(low)+"_"+std::to_string(high)+"_"+kind;
  d.source=base+"/Nominal_C"+std::to_string(low)+"-"+std::to_string(high)+"_n1_"+kind+".root";
  if(d.eec){std::sscanf(kind.c_str(),"EEC_J%d-%d_T2",&d.jetLow,&d.jetHigh);}
  TFile f(d.source.c_str(),"READ");Require(!f.IsZombie(),"Cannot read "+d.source);
  d.gen=Hist(f,"generated");d.reco=Hist(f,"reconstructed_corrected");
  d.ratio=Graph(f,"corrected_over_gen");d.valid=Hist(f,"corrected_over_gen_valid");
  if(!d.eec){d.raw=Hist(f,"reconstructed_uncorrected");d.rawRatio=Graph(f,"uncorrected_over_gen");d.rawValid=Hist(f,"uncorrected_over_gen_valid");}
  auto* p=dynamic_cast<TNamed*>(f.Get("provenance"));auto* u=dynamic_cast<TNamed*>(f.Get("uncertainty_model"));
  Require(p&&u,"Missing source metadata");d.provenance=p->GetTitle();d.uncertainty=u->GetTitle();
  SameBins(*d.gen,*d.reco);ValidateGraph(*d.gen,*d.valid,*d.ratio);
  if(d.raw){SameBins(*d.gen,*d.raw);ValidateGraph(*d.gen,*d.rawValid,*d.rawRatio);}
  d.before=Snapshot(d);return d;
}
Data PP(TFile& reco,TFile& gen,const std::string& kind,const std::string& rrPath,const std::string& rgPath){
  Data d;d.pp=true;d.kind=kind;d.id="pp_"+kind;d.source=rrPath+";"+rgPath;
  const std::string variable=kind.substr(5),suffix=variable=="Pt"?"_C0":"_C0T2";
  const std::string key="track/track"+variable+suffix,raw="trackUncorrected/trackUncorrected"+variable+suffix;
  d.gen=Hist(gen,key);d.reco=Hist(reco,key);d.raw=Hist(reco,raw);
  auto qaReco=Hist(reco,"eventQA/selectedActivityWeighted"),qaGen=Hist(gen,"eventQA/selectedActivityWeighted");
  Require(State(*qaReco)==State(*qaGen),"PP selected-activity normalizers differ");
  d.normalizer=qaReco->GetBinContent(5);Require(d.normalizer==48240166.376722224,"PP selected-event denominator changed");
  d.scale=1./d.normalizer;auto beforeGen=State(*d.gen),beforeReco=State(*d.reco),beforeRaw=State(*d.raw);
  for(auto* h:{d.gen.get(),d.reco.get(),d.raw.get()}){
    Require(h->GetSumw2N()==h->GetNbinsX()+2,"Missing stored track Sumw2");h->Scale(d.scale);
  }
  // Source projections are already bin-width densities. Apply no second width scaling.
  for(auto pair:{std::make_pair(d.gen.get(),key),std::make_pair(d.reco.get(),key),std::make_pair(d.raw.get(),raw)})SameBins(*d.gen,*pair.first);
  auto originalGen=Hist(gen,key),originalReco=Hist(reco,key),originalRaw=Hist(reco,raw);
  Require(State(*originalGen)==beforeGen&&State(*originalReco)==beforeReco&&State(*originalRaw)==beforeRaw,"Normalization mutated input objects");
  for(int b=0;b<=d.gen->GetNbinsX()+1;++b){
    for(auto pair:{std::make_pair(d.gen.get(),originalGen.get()),std::make_pair(d.reco.get(),originalReco.get()),std::make_pair(d.raw.get(),originalRaw.get())}){
      Require(pair.first->GetBinContent(b)==pair.second->GetBinContent(b)*d.scale,"PP normalization changed content unexpectedly");
      Require(std::abs(pair.first->GetBinError(b)-pair.second->GetBinError(b)*d.scale)<=1e-14*std::max(1.,pair.first->GetBinError(b)),"PP normalization changed error unexpectedly");
    }
  }
  Ratio(*d.reco,*d.gen,d.ratio,d.valid,"corrected_over_gen");Ratio(*d.raw,*d.gen,d.rawRatio,d.rawValid,"uncorrected_over_gen");
  std::ostringstream normText;normText<<std::setprecision(17)<<d.normalizer;
  d.provenance="reco="+rrPath+"; gen="+rgPath+"; common selected weighted events="+normText.str()+"; native bin-width densities; single event normalization only; angles exact stored2--3GeV T2; matching source coverage does not prove event-ID equality";
  d.uncertainty="Independent histogram Sumw2 propagation; common selected-event normalizer fixed; cross-file/event covariance not supplied; pp ratios formed from saved numerical histograms";
  d.before=Snapshot(d);return d;
}
Ranges Bounds(const std::vector<Data*>& group,bool zoom){
  Ranges r;auto& d=*group.front();r.xmin=zoom?.008:d.gen->GetXaxis()->GetXmin();r.xmax=zoom?.39:d.gen->GetXaxis()->GetXmax();r.logX=zoom;
  double lo=std::numeric_limits<double>::infinity(),hi=0,minPositive=std::numeric_limits<double>::infinity(),rl=0,rh=2;bool nonpositive=false;
  for(auto* data:group){
    for(auto* h:{data->gen.get(),data->reco.get(),data->raw.get()})if(h)for(int b=1;b<=h->GetNbinsX();++b){
      if(h->GetBinCenter(b)<r.xmin||h->GetBinCenter(b)>r.xmax)continue;
      double y=h->GetBinContent(b),e=h->GetBinError(b);Require(std::isfinite(y)&&std::isfinite(e),"Nonfinite source bin");
      lo=std::min(lo,y-e);hi=std::max(hi,y+e);
      if(y!=0||e!=0){if(y-e<=0)nonpositive=true;else minPositive=std::min(minPositive,y-e);}
    }
    for(auto* graph:{data->ratio.get(),data->rawRatio.get()})if(graph)for(int k=0;k<graph->GetN();++k){
      if(graph->GetPointX(k)<r.xmin||graph->GetPointX(k)>r.xmax)continue;
      rl=std::min(rl,graph->GetPointY(k)-graph->GetErrorY(k));rh=std::max(rh,graph->GetPointY(k)+graph->GetErrorY(k));
    }
  }
  r.logY=(d.kind=="trackPt"||d.eec)&&!nonpositive&&std::isfinite(minPositive);
  if(r.logY){r.ymin=minPositive/1.5;r.ymax=d.eec?hi*1.5:hi*std::pow(std::max(hi/minPositive,2.),.5);}
  else{r.ymin=std::min(0.,lo-std::abs(lo)*.12);r.ymax=std::max(hi*2.8,r.ymin+1.);}
  double span=rh-rl;r.rmin=rl<0?rl-.07*span:0;r.rmax=rh>2?rh+.07*span:2;
  return r;
}
int NonpositivePopulated(const TH1D& h){int n=0;for(int b=1;b<=h.GetNbinsX();++b)if(h.GetBinContent(b)<=0&&(h.GetBinContent(b)!=0||h.GetBinError(b)!=0))++n;return n;}
void Draw(Data& d,const Ranges& r,const std::string& file,bool zoom,std::ofstream& ranges){
  auto* drawer=Drawer(d.eec);TH1D upper((d.id+"_upper").c_str(),"",1,r.xmin,r.xmax);upper.SetDirectory(nullptr);upper.SetStats(false);upper.SetMinimum(r.ymin);upper.SetMaximum(r.ymax);
  const std::string x=d.eec?"#Delta r":(d.kind=="trackPt"?"p_{T}^{trk} (GeV)":(d.kind=="trackEta"?"#eta":"#varphi"));
  const std::string prefix=d.yieldDensity?"":"(1/#Sigmaw_{evt}) ";
  const std::string y=d.eec?"EEC (common raw scale)":(d.kind=="trackPt"?prefix+"dN/dp_{T}"+(d.yieldDensity?" (GeV^{-1})":""):(d.kind=="trackEta"?prefix+"dN/d#eta":prefix+"dN/d#varphi"));
  drawer->SetLogX(r.logX);drawer->SetLogY(r.logY);drawer->DrawHistogramToUpperPad(&upper,"",y.c_str()," ","AXIS");
  gPad->SetFillColor(kWhite);gPad->GetCanvas()->SetFillColor(kWhite);
  // The archived canvases saved display-only TH1 axis ranges. Clear these
  // on detached display clones so full views include every native source bin.
  int logEmptyBins=0;
  for(auto* h:{d.gen.get(),d.reco.get(),d.raw.get()})if(h){
    h->GetXaxis()->SetRange(0,0);h->GetYaxis()->SetRange(0,0);h->SetMinimum();h->SetMaximum();
    for(int b=1;b<=h->GetNbinsX();++b){
      if(h->GetBinCenter(b)<r.xmin||h->GetBinCenter(b)>r.xmax)continue;
      double v=h->GetBinContent(b),e=h->GetBinError(b);
      if(r.logY&&v==0&&e==0){++logEmptyBins;continue;}
      Require((!r.logY||v-e>0)&&v-e>=r.ymin&&v+e<=r.ymax,"Upper frame would clip a populated source bin/error");
    }
  }
  for(auto* graph:{d.ratio.get(),d.rawRatio.get()})if(graph)for(int k=0;k<graph->GetN();++k){
    double x=graph->GetPointX(k),y=graph->GetPointY(k),e=graph->GetErrorY(k);
    if(x<r.xmin||x>r.xmax)continue;
    Require(y-e>=r.rmin&&y+e<=r.rmax,"Ratio frame would clip valid source point/error");
    if(!zoom)Require(x-graph->GetErrorX(k)>=r.xmin-1e-12&&x+graph->GetErrorX(k)<=r.xmax+1e-12,"Full frame would clip a native x error");
  }
  Style(*d.gen,0);Style(*d.reco,1);if(d.raw)Style(*d.raw,2);
  d.gen->Draw("E1 SAME");if(d.raw)d.raw->Draw("E1 SAME");d.reco->Draw("E1 SAME");
  if(!r.logY&&r.ymin<0){TLine zero(r.xmin,0,r.xmax,0);zero.SetLineColor(kGray+1);zero.DrawClone();}
  const std::string centrality=d.pp?"Inclusive tracks":std::to_string(d.low)+"-"+std::to_string(d.high)+"%, inclusive tracks";
  if(d.eec){
    Text(.31,.945,"PYTHIA+HIJING, OO");
    Text(.31,.885,"#sqrt{s_{NN}} = 5.36 TeV, "+std::to_string(d.low)+"-"+std::to_string(d.high)+"%",37);
    Text(.31,.825,"Jet p_{T}: "+std::to_string(d.jetLow)+"-"+std::to_string(d.jetHigh)+" GeV");
    Text(.31,.765,"Track p_{T} > 2 GeV, n = 1",37);
  }else{
    Text(.31,.880,d.pp?"Pythia, pp":"PYTHIA+HIJING, OO");
    Text(.31,.813,d.pp?"#sqrt{s} = 5.36 TeV":"#sqrt{s_{NN}} = 5.36 TeV");
    Text(.31,.746,centrality);
    if(d.kind!="trackPt")Text(.31,.679,"2 < p_{T}^{trk} < 3 GeV");
  }
  TLegend legend(d.eec?.31:.43,d.eec?.61:.35,.95,d.eec?.745:.62);legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextFont(63);legend.SetTextSize(d.legendTextSize);
  legend.AddEntry(d.gen.get(),"Gen. particles","pe");legend.AddEntry(d.reco.get(),d.eec?"Single-track corr.":"Corr. tracks","pe");
  if(d.raw)legend.AddEntry(d.raw.get(),"Reco. tracks","pe");legend.Draw();
  if(d.eec)Text(.31,.555,zoom?"Zoom; pair corr. OFF":"Full range; pair corr. OFF",37);
  TH1D lower((d.id+"_lower").c_str(),"",1,r.xmin,r.xmax);lower.SetDirectory(nullptr);lower.SetStats(false);lower.SetMinimum(r.rmin);lower.SetMaximum(r.rmax);
  drawer->SetLogY(false);drawer->SetTitleSizeY(36);drawer->SetTitleOffsetY(2.0);
  drawer->DrawHistogramToLowerPad(&lower,x.c_str(),d.compactRatio?"Reco/Gen":"#splitline{Reco tracks /}{Gen particles}"," ","AXIS");
  TLine unity(r.xmin,1,r.xmax,1);unity.SetLineColor(kGray+1);unity.SetLineStyle(2);unity.SetLineWidth(1);unity.Draw();
  if(r.rmin<0){TLine zero(r.xmin,0,r.xmax,0);zero.SetLineColor(kGray+1);zero.DrawClone();}
  Style(*d.ratio,1);if(d.rawRatio){Style(*d.rawRatio,2);d.rawRatio->Draw("PE SAME");}d.ratio->Draw("PE SAME");
  gPad->GetCanvas()->Modified();gPad->GetCanvas()->Update();gPad->GetCanvas()->SaveAs(file.c_str());
  Require(Snapshot(d)==d.before,"Drawing changed numeric source for "+d.id);
  ranges<<d.id<<','<<(zoom?"zoom":"full")<<','<<r.xmin<<','<<r.xmax<<','<<r.ymin<<','<<r.ymax<<','<<r.rmin<<','<<r.rmax<<','<<r.logX<<','<<r.logY<<",0,"<<logEmptyBins<<'\n';
}
void Export(Data& d,TFile& f,std::ofstream& hist,std::ofstream& ratio,std::ofstream& objects,std::ofstream& checks){
  auto* dir=f.mkdir(d.id.c_str());dir->cd();
  d.gen->Write("generated");d.reco->Write("reconstructed_corrected");d.valid->Write("corrected_over_gen_valid");d.ratio->Write("corrected_over_gen");
  if(d.raw){d.raw->Write("reconstructed_uncorrected");d.rawValid->Write("uncorrected_over_gen_valid");d.rawRatio->Write("uncorrected_over_gen");}
  TNamed("provenance",d.provenance.c_str()).Write();TNamed("uncertainty_model",d.uncertainty.c_str()).Write();
  for(int b=0;b<=d.gen->GetNbinsX()+1;++b){
    hist<<d.id<<','<<b<<','<<(b==0?"underflow":(b==d.gen->GetNbinsX()+1?"overflow":"regular"))<<','<<d.gen->GetXaxis()->GetBinLowEdge(b)<<','<<d.gen->GetXaxis()->GetBinUpEdge(b)<<','<<d.gen->GetBinContent(b)<<','<<d.gen->GetBinError(b)<<','<<d.reco->GetBinContent(b)<<','<<d.reco->GetBinError(b)<<','<<(d.raw?d.raw->GetBinContent(b):NaN)<<','<<(d.raw?d.raw->GetBinError(b):NaN)<<','<<d.gen->GetSumw2()->At(b)<<','<<d.reco->GetSumw2()->At(b)<<','<<(d.raw?d.raw->GetSumw2()->At(b):NaN)<<'\n';
  }
  int k=0,j=0;
  for(int b=1;b<=d.gen->GetNbinsX();++b){
    bool v=d.valid->GetBinContent(b)>0,w=d.rawValid&&d.rawValid->GetBinContent(b)>0;
    ratio<<d.id<<','<<b<<','<<d.gen->GetXaxis()->GetBinLowEdge(b)<<','<<d.gen->GetXaxis()->GetBinUpEdge(b)<<','<<(v?d.ratio->GetPointY(k):NaN)<<','<<(v?d.ratio->GetErrorY(k):NaN)<<','<<v<<','<<(w?d.rawRatio->GetPointY(j):NaN)<<','<<(w?d.rawRatio->GetErrorY(j):NaN)<<','<<w<<','<<(v?d.ratio->GetPointX(k):d.gen->GetBinCenter(b))<<','<<(v?d.ratio->GetErrorX(k):d.gen->GetBinWidth(b)/2)<<'\n';
    if(v)++k;if(w)++j;
  }
  checks<<d.id<<"\tPASS\t"<<d.gen->GetNbinsX()<<'\t'<<d.ratio->GetN()<<'\t'<<(d.rawRatio?d.rawRatio->GetN():0)<<'\t'<<NonpositivePopulated(*d.gen)<<'\t'<<NonpositivePopulated(*d.reco)<<'\t'<<(d.raw?NonpositivePopulated(*d.raw):0)<<'\t'<<d.normalizer<<'\t'<<d.scale<<'\n';
  objects<<d.id<<'\t'<<d.source<<'\t'<<d.kind<<'\t'<<d.scale<<'\t'<<d.normalizer<<'\t'<<(d.yieldDensity?"Reco/Gen rebuilt from grouped weighted yields without event normalization":(d.pp?"new independent ratios from saved normalized histograms":"stored histograms/graphs/masks copied exactly"))<<'\n';
}
}
void drawTrackingJussi(const char* archiveDirectory,const char* ppRecoFile,const char* ppGenFile,const char* outputDirectory,const char* panelDirectory){
  using namespace TrackingJussi;
  gROOT->SetBatch(true);TH1::AddDirectory(false);TStyle previous(*gStyle);gStyle->SetOptStat(0);
  const std::string out=outputDirectory,panels=panelDirectory;
  std::vector<Data> data;data.reserve(21);
  const std::vector<std::string> kinds={"trackPt","trackEta","trackPhi","EEC_J40-80_T2","EEC_J80-120_T2","EEC_J120-160_T2"};
  for(auto bounds:{std::make_pair(0,30),std::make_pair(30,50),std::make_pair(50,90)})for(const auto& kind:kinds)data.push_back(Archive(archiveDirectory,bounds.first,bounds.second,kind));
  TFile rr(ppRecoFile,"READ"),rg(ppGenFile,"READ");Require(!rr.IsZombie()&&!rg.IsZombie(),"Cannot open pp sources");
  for(const std::string kind:{"trackPt","trackEta","trackPhi"})data.push_back(PP(rr,rg,kind,ppRecoFile,ppGenFile));
  std::ofstream ranges(out+"/qa/display_ranges.csv"),checks(out+"/qa/numerical_checks.tsv"),objects(out+"/provenance/source_objects.tsv"),hist(out+"/numerical/histograms.csv"),ratio(out+"/numerical/ratios.csv");
  for(auto* file:{&ranges,&checks,&objects,&hist,&ratio}){Require(bool(*file),"Cannot open numerical/provenance export");*file<<std::setprecision(17);}
  ranges<<"dataset,view,x_min,x_max,y_min,y_max,ratio_min,ratio_max,log_x,log_y,numeric_clipping_full,empty_zero_bins_on_log_y\n";
  checks<<"dataset\tstatus\tnative_bins\tcorrected_ratio_points\tuncorrected_ratio_points\tgen_nonpositive_populated\treco_nonpositive_populated\traw_nonpositive_populated\tnormalizer\tscale\n";
  objects<<"dataset\tsource\tchannel\tapplied_scale\tfixed_normalizer\tratio_source\n";
  hist<<"dataset,bin,flow,low,high,gen,gen_error,reco,reco_error,uncorrected,uncorrected_error,gen_sumw2,reco_sumw2,uncorrected_sumw2\n";
  ratio<<"dataset,bin,low,high,ratio,ratio_error,valid,uncorrected_ratio,uncorrected_ratio_error,uncorrected_valid,x,x_error\n";
  TFile numerical((out+"/numerical/numerical.root").c_str(),"CREATE");Require(!numerical.IsZombie(),"Refusing existing/unwritable numerical output");
  numerical.cd();TNamed("display_label_correction","OO display corrected to owner-confirmed PYTHIA+HIJING5.36TeV; original provenance/keys preserved").Write();
  for(auto& d:data){
    std::vector<Data*> group;for(auto& other:data)if(other.kind==d.kind&&other.pp==d.pp)group.push_back(&other);
    Draw(d,Bounds(group,false),panels+"/"+d.id+".pdf",false,ranges);
    if(d.eec)Draw(d,Bounds(group,true),panels+"/"+d.id+"_zoom.pdf",true,ranges);
    Export(d,numerical,hist,ratio,objects,checks);
  }
  numerical.Write();numerical.Close();
  TFile readback((out+"/numerical/numerical.root").c_str(),"READ");Require(!readback.IsZombie(),"Cannot read numerical export");
  int objectsChecked=0;
  for(auto& d:data){
    Require(Snapshot(d)==d.before,"Export changed numeric source for "+d.id);
    for(const auto& pair:d.before){
      auto* object=readback.Get((d.id+"/"+pair.first).c_str());Require(object,"Missing readback object");
      const auto state=object->InheritsFrom("TH1")?State(*dynamic_cast<TH1*>(object)):State(*dynamic_cast<TGraphErrors*>(object));
      Require(state==pair.second,"ROOT readback changed values/errors/edges/masks for "+d.id+"/"+pair.first);++objectsChecked;
    }
  }
  for(auto* file:{&ranges,&checks,&objects,&hist,&ratio}){file->flush();Require(bool(*file),"Numerical/provenance export write failed");}
  previous.Copy(*gStyle);
  std::cout<<"TRACKING_JUSSI_PASS DATASETS="<<data.size()<<" NUMERIC_OBJECTS="<<objectsChecked<<" NO_REBIN_NO_FITS_NO_PHYSICS_VALIDATION\n";
}
