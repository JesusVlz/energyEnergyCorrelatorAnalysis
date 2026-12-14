#!/usr/bin/env python3
"""Receipt-bound, bounded-memory nominal OO fullchain reduction for AN 7F.

This is a selective analysis input, not a replacement full campaign ROOT file.
Only native nominal EEC, inclusive covariance, jet-pT/centrality exposure, event
counters, canonical JCard and fixed status metadata are retained. A and B are
never combined. Sources are staged, SHA256 checked, consumed and removed one at
a time. No publication, job submission, or source modification is performed.
"""
import argparse
from datetime import datetime, timezone
import gc
import hashlib
import json
import math
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time

CARDS = ('OO_MC_split_Nominal_allCones', 'OO_MC_split_GenGen')
RUNTIME_CARD_KEYS = frozenset(('InputFiles', 'MixingFileList', 'MixingFileListPath',
    'OOClosureOutputPrefix', 'OOClosureOutputPrefixString', 'PairExportFileString'))
STATUS_KEYS = ('Run3SingleTrackUncertaintyStatus', 'Run3PairDataMCUncertaintyStatus',
    'Run3PairSupportPolicy', 'Run3PairTableStatisticsStatus', 'Run3JERStatus',
    'Run3TrackSelectionStatus')
NATIVE_KEYS = ('energyEnergyCorrelator', 'jetPtUnfoldingCovariance')
SOURCE_PREFIX = '/eos/user/j/jvelazqu/HIN/eec-outputs/newOOMC/'
LIMITATIONS = [
    'Selective nominal input; not a complete native campaign merge.',
    'Nominal tracking tables, selections and pair corrections are fixed. Deferred tracking/pair variations are omitted.',
    'jetPtUnfoldingCovariance describes inclusive EEC and has no pairing or subevent axis; it is not background or S0-signal covariance.',
    'Method-specific background covariance and inclusive/background cross-covariance were not persisted in these sources.',
    'Precision promotion preserves existing source float-cell values; it cannot repair any within-job float accumulation or missing covariance terms.',
    'Histogram reduction does not establish full-analysis closure or assign residual nonclosure uncertainty.',
    'A uses the pair-map training population; preserve B as independent holdout and document asymmetry in reciprocal tests.',
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def remote_url(path):
    path = str(path)
    require(path.startswith(SOURCE_PREFIX) and not any(c in path for c in ('\n','\r','\x00')) and '..' not in Path(path).parts, 'Unexpected source/receipt path')
    return 'root://eosuser.cern.ch/' + path


def transfer(url, target, timeout):
    subprocess.run(['xrdcp','--nopbar','--cksum','adler32',url,str(target)], check=True, timeout=timeout)


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def load_root():
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gInterpreter.Declare(r'''
#include <TH1.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THnBase.h>
#include <THnSparse.h>
#include <TAxis.h>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
namespace ANNominalReduce {
struct Cell { long double value=0, absolute=0, error2=0; };
class Sum {
  std::vector<TAxis> axes;
  std::vector<std::size_t> strides;
  std::vector<Cell> cells;
  long double entries=0;
  bool jetProjection=false;
  void finite(double x) const { if(!std::isfinite(x)) throw std::runtime_error("Nonfinite selected histogram cell"); }
  std::size_t index(const std::vector<Int_t>& c) const {
    std::size_t i=0;
    for(std::size_t d=0;d<axes.size();++d) {
      if(c[d]<0||c[d]>axes[d].GetNbins()+1) throw std::runtime_error("Invalid flow coordinate");
      i+=strides[d]*c[d];
    }
    return i;
  }
  void coordinate(std::size_t i,std::vector<Int_t>& c) const {
    for(std::size_t d=axes.size();d-->0;) { c[d]=i/strides[d];i%=strides[d]; }
  }
  void sameAxis(const TAxis& a,const TAxis& b) const {
    if(a.GetNbins()!=b.GetNbins()) throw std::runtime_error("Native axis dimension differs");
    for(int i=1;i<=a.GetNbins()+1;++i)
      if(a.GetBinLowEdge(i)!=b.GetBinLowEdge(i)) throw std::runtime_error("Native axis edges differ");
    for(int i=1;i<=a.GetNbins();++i)
      if(std::string(a.GetBinLabel(i))!=b.GetBinLabel(i)) throw std::runtime_error("Native axis labels differ");
  }
  void init(const std::vector<const TAxis*>& source) {
    std::size_t size=1;
    for(const auto* axis:source) { axes.push_back(*axis);strides.push_back(size);size*=axis->GetNbins()+2; }
    // Fixed cardinality guard, independent of source count. 2 GiB/key maximum.
    if(size>2ULL*1024*1024*1024/sizeof(Cell)) throw std::runtime_error("Selected accumulator exceeds 2 GiB/key guard");
    cells.resize(size);
  }
  void update(std::size_t i,double v,double e) {
    finite(v);finite(e);if(e<0) throw std::runtime_error("Negative squared error");
    auto& b=cells[i];b.value+=v;b.absolute+=std::abs(v);b.error2+=e;
  }
  void checkValue(std::size_t i,double v,double e) const {
    finite(v);finite(e);const auto& b=cells[i];
    if(std::abs(v-b.value)>std::max(1.e-12L,b.absolute*2.e-12L)) throw std::runtime_error("Selected bin sum mismatch");
    if(std::abs(e-b.error2)>std::max(1.e-12L,std::abs(b.error2)*2.e-12L)) throw std::runtime_error("Selected Sumw2 mismatch");
  }
public:
  Sum(const THnBase* h,bool jet=false):jetProjection(jet) {
    std::vector<const TAxis*> source;
    if(jet) { if(h->GetNdimensions()!=6)throw std::runtime_error("Unexpected inclusiveJet axes");source={h->GetAxis(0),h->GetAxis(4)}; }
    else for(int d=0;d<h->GetNdimensions();++d)source.push_back(h->GetAxis(d));
    init(source);
  }
  Sum(const TH1* h) { if(h->GetDimension()!=1)throw std::runtime_error("Expected one-dimensional event counter");init({h->GetXaxis()}); }
  std::size_t Bytes() const { return cells.size()*sizeof(Cell); }
  std::size_t CellCount() const { return cells.size(); }
  void Add(const THnBase* h) {
    if(!h->GetCalculateErrors())throw std::runtime_error("Native selected sparse lacks Sumw2");
    if(jetProjection) { sameAxis(axes[0],*h->GetAxis(0));sameAxis(axes[1],*h->GetAxis(4)); }
    else { if(h->GetNdimensions()!=int(axes.size()))throw std::runtime_error("Native dimension differs");for(int d=0;d<h->GetNdimensions();++d)sameAxis(axes[d],*h->GetAxis(d)); }
    finite(h->GetEntries());entries+=h->GetEntries();
    std::vector<Int_t> full(h->GetNdimensions()),c(axes.size());
    for(Long64_t i=0;i<h->GetNbins();++i) {
      const double value=h->GetBinContent(i,full.data()),error2=h->GetBinError2(i);
      if(jetProjection) {c[0]=full[0];c[1]=full[4];}else c=full;
      update(index(c),value,error2);
    }
  }
  void Add(const TH1* h) {
    sameAxis(axes[0],*h->GetXaxis());finite(h->GetEntries());entries+=h->GetEntries();
    for(int i=0;i<h->GetNcells();++i)update(i,h->GetBinContent(i),std::pow(h->GetBinError(i),2));
  }
  THnSparseD* Sparse(const char* name,const char* title) const {
    std::vector<int> nb;std::vector<double> lo,hi;
    for(const auto& a:axes){nb.push_back(a.GetNbins());lo.push_back(a.GetXmin());hi.push_back(a.GetXmax());}
    auto* h=new THnSparseD(name,title,axes.size(),nb.data(),lo.data(),hi.data());h->Sumw2();
    for(std::size_t d=0;d<axes.size();++d) {
      *h->GetAxis(d)=axes[d];h->GetAxis(d)->SetParent(h);h->GetAxis(d)->SetCanExtend(false);h->GetAxis(d)->SetRange(0,0);
    }
    std::vector<Int_t> c(axes.size());
    for(std::size_t i=0;i<cells.size();++i)if(cells[i].value!=0||cells[i].error2!=0) {
      coordinate(i,c);const auto b=h->GetBin(c.data(),true);
      h->SetBinContent(b,double(cells[i].value));h->SetBinError2(b,double(cells[i].error2));
    }
    h->SetEntries(double(entries));return h;
  }
  TH2D* Jet(const char* name) const {
    std::vector<double> x,y;
    for(int i=1;i<=axes[0].GetNbins()+1;++i)x.push_back(axes[0].GetBinLowEdge(i));
    for(int i=1;i<=axes[1].GetNbins()+1;++i)y.push_back(axes[1].GetBinLowEdge(i));
    auto* h=new TH2D(name,"Native jet pT by centrality;jet pT;centrality",x.size()-1,x.data(),y.size()-1,y.data());h->Sumw2();
    *h->GetXaxis()=axes[0];*h->GetYaxis()=axes[1];h->GetXaxis()->SetParent(h);h->GetYaxis()->SetParent(h);h->SetCanExtend(TH1::kNoAxis);h->GetXaxis()->SetRange(0,0);h->GetYaxis()->SetRange(0,0);
    std::vector<Int_t> c(2);
    for(std::size_t i=0;i<cells.size();++i){coordinate(i,c);h->SetBinContent(c[0],c[1],double(cells[i].value));h->SetBinError(c[0],c[1],std::sqrt(double(cells[i].error2)));}
    h->SetEntries(double(entries));return h;
  }
  TH1D* Events(const char* name) const {
    std::vector<double> x;for(int i=1;i<=axes[0].GetNbins()+1;++i)x.push_back(axes[0].GetBinLowEdge(i));
    auto* h=new TH1D(name,"Verified source event counters",x.size()-1,x.data());h->Sumw2();*h->GetXaxis()=axes[0];h->GetXaxis()->SetParent(h);h->SetCanExtend(TH1::kNoAxis);h->GetXaxis()->SetRange(0,0);
    for(std::size_t i=0;i<cells.size();++i){h->SetBinContent(i,double(cells[i].value));h->SetBinError(i,std::sqrt(double(cells[i].error2)));}
    h->SetEntries(double(entries));return h;
  }
  void Check(const THnBase* h) const {
    if(h->GetNdimensions()!=int(axes.size()))throw std::runtime_error("Output native dimension differs");
    for(std::size_t d=0;d<axes.size();++d)sameAxis(axes[d],*h->GetAxis(d));
    if(h->GetEntries()!=double(entries))throw std::runtime_error("Selected entries mismatch");
    std::vector<bool> seen(cells.size());std::vector<Int_t> c(axes.size());
    for(Long64_t b=0;b<h->GetNbins();++b){const double v=h->GetBinContent(b,c.data());const auto i=index(c);checkValue(i,v,h->GetBinError2(b));seen[i]=true;}
    for(std::size_t i=0;i<cells.size();++i)if(!seen[i]&&(cells[i].value!=0||cells[i].error2!=0))throw std::runtime_error("Missing selected populated cell");
  }
  void Check(const TH1* h) const {
    sameAxis(axes[0],*h->GetXaxis());
    if(jetProjection)sameAxis(axes[1],*h->GetYaxis());
    if(h->GetEntries()!=double(entries))throw std::runtime_error("Selected entries mismatch");
    if(jetProjection) {auto* h2=dynamic_cast<const TH2D*>(h);if(!h2)throw std::runtime_error("Expected jet TH2D");std::vector<Int_t> c(2);for(std::size_t i=0;i<cells.size();++i){coordinate(i,c);checkValue(i,h2->GetBinContent(c[0],c[1]),std::pow(h2->GetBinError(c[0],c[1]),2));}}
    else for(std::size_t i=0;i<cells.size();++i)checkValue(i,h->GetBinContent(i),std::pow(h->GetBinError(i),2));
  }
};
std::vector<double> Summary(const THnBase* h) {
  long double s=0,a=0,e=0;for(Long64_t i=0;i<h->GetNbins();++i){const double v=h->GetBinContent(i),w=h->GetBinError2(i);if(!std::isfinite(v)||!std::isfinite(w)||w<0)throw std::runtime_error("Invalid selected source bin");s+=v;a+=std::abs(v);e+=w;}
  return {h->GetEntries(),double(s),double(a),double(e),double(h->GetNbins())};
}
}
''')
    return ROOT


def open_root(ROOT, path, mode='READ'):
    f = ROOT.TFile.Open(str(path), mode)
    require(f and f.IsOpen() and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered), 'Unreadable ROOT: ' + str(path))
    ROOT.SetOwnership(f, True)
    return f


def unique_keys(directory):
    keys = {}
    for key in directory.GetListOfKeys():
        name = str(key.GetName())
        require(name not in keys, 'Multiple key cycles: ' + name)
        keys[name] = key
    return keys


def card_value(obj):
    if obj.InheritsFrom('TObjString'):
        return {'class': str(obj.ClassName()), 'value': str(obj.GetString())}
    require(obj.InheritsFrom('TVectorT<float>') or obj.InheritsFrom('TVectorT<double>'), 'Unsupported JCard type')
    values = [float(obj(i)) for i in range(obj.GetLwb(), obj.GetUpb()+1)]
    require(all(math.isfinite(v) for v in values), 'Nonfinite JCard')
    return {'class': str(obj.ClassName()), 'lower_bound': int(obj.GetLwb()), 'value': values}


def read_card(rootfile):
    import ROOT
    d = rootfile.GetDirectory('JCard')
    require(d, 'Missing native JCard')
    result = {}
    for name,key in unique_keys(d).items():
        obj = key.ReadObj()
        restore_ownership(ROOT, d, obj)
        result[name] = card_value(obj)
        restore_ownership(ROOT, d, obj)
        del obj
    return result


def restore_ownership(ROOT, directory, obj):
    # FindObject(name) avoids passing obj to another non-const pointer API.
    # Equal names alone do not establish ownership: compare C++ addresses.
    registered = directory.GetList().FindObject(obj.GetName())
    file_owned = bool(registered) and ROOT.addressof(registered) == ROOT.addressof(obj)
    ROOT.SetOwnership(obj, not file_owned)


def selected_object(ROOT, f, name):
    key = unique_keys(f).get(name)
    require(key, 'Missing selected key: ' + name)
    obj = key.ReadObj()
    restore_ownership(ROOT, f, obj)
    return obj


def read_statuses(ROOT, f):
    result = {}
    for name in STATUS_KEYS:
        obj = selected_object(ROOT, f, name)
        require(obj.InheritsFrom('TNamed') and not obj.InheritsFrom('TH1'), 'Invalid status metadata: '+name)
        result[name] = str(obj.GetTitle())
        restore_ownership(ROOT, f, obj)
        del obj
    return result


def schema(obj):
    axes = ([obj.GetAxis(i) for i in range(obj.GetNdimensions())]
            if obj.InheritsFrom('THnBase') else [obj.GetXaxis()])
    return {'class': str(obj.ClassName()), 'axes': [
        {'edges': [float(a.GetBinLowEdge(i)) for i in range(1, a.GetNbins()+2)],
         'labels': [str(a.GetBinLabel(i)) for i in range(1, a.GetNbins()+1)]}
        for a in axes]}


def check_card(card, card_id):
    expected = {'DataType': 10, 'McCorrelationType': 0 if card_id == CARDS[0] else 3,
        'BackgroundMethods': 7 if card_id == CARDS[0] else 0,
        'DisableTrackPairEfficiencyCorrection': 0 if card_id == CARDS[0] else 1,
        'MatchJets': 0, 'TrackEfficiencyVariation': 0, 'Run3TrackSelection': 0,
        'MinPairTrackPt': 2, 'TrackEtaCut': 2.4, 'MinTrackPtCut': .5,
        'MaxTrackPtCut': 500, 'VertexMaxDistance': 3, 'Run3JEC': 1,
        'Run3JetID': 1, 'ApplyJetVeto': 1, 'MinJetPtCut': 40,
        'MaxEventsPerFile': 0, 'SubeventCut': 2}
    for key, value in expected.items():
        actual = card.get(key, {}).get('value')
        require(isinstance(actual, list) and len(actual) == 1 and
                abs(actual[0]-value) <= max(1.e-6, abs(value)*1.e-6), 'Unexpected nominal card ' + key)
    require(card['WeightExponent']['value'] == [1., 2.], 'Energy-weight exponents differ')
    require(card['Run3TrackSelectionString']['value'] == 'Nominal', 'Track selection is not nominal')


def review_inventory(args):
    require(sha256(args.inventory) == args.inventory_sha256, 'Frozen inventory SHA256 differs')
    inventory = json.loads(args.inventory.read_text())
    require(inventory['input_count'] == 817 and inventory['total_source_events'] == 99668000, 'Unexpected campaign exposure')
    card = next(c for c in inventory['cards'] if c['card_id'] == args.card)
    require(sha256(args.inventory.parent / (args.card+'.input')) == card['card_sha256'], 'Frozen nominal card SHA differs')
    for fold in ('A', 'B'):
        require([r['index'] for r in card['folds'][fold]] == list(range(817)), 'Missing or repeated source indices')
        require(all(r['fold'] == fold for r in card['folds'][fold]), 'Fold mismatch')
    for a,b in zip(card['folds']['A'], card['folds']['B']):
        require(a['source_input'] == b['source_input'], 'A/B source identities differ')
        require(a['expected_raw_events']+b['expected_raw_events'] == a['source_input']['entries'], 'A/B event partition differs')
    other = next(c for c in inventory['cards'] if c['card_id'] != args.card)
    for fold in ('A', 'B'):
        for r,s in zip(card['folds'][fold], other['folds'][fold]):
            require(r['source_input'] == s['source_input'] and r['expected_raw_events'] == s['expected_raw_events'], 'Reco/Gen source partition differs')
    records = card['folds'][args.fold]
    if args.max_inputs:
        records = records[:args.max_inputs]
    return inventory, card, records


def run(args):
    code_sha256 = sha256(__file__)
    inventory, card, records = review_inventory(args)
    plan = {'card_id': args.card, 'fold': args.fold, 'input_count': len(records),
        'expected_raw_events': sum(r['expected_raw_events'] for r in records),
        'source_bytes': sum(r['size_bytes'] for r in records),
        'largest_staged_file_bytes': max(r['size_bytes'] for r in records),
        'inventory_sha256': args.inventory_sha256, 'card_sha256': card['card_sha256'],
        'selected_keys': [*NATIVE_KEYS, 'inclusiveJet -> inclusiveJetPtCentrality', 'nEvents', 'JCard', *STATUS_KEYS],
        'receipt_access': 'Normal mode uses single-attempt xrdcp into local scratch; no EOS/AFS mount dependency for payloads or receipts.',
        'memory_design': 'One source file and selected object at a time; dense long-double sums; <=2 GiB/key guard; no global string-key histogram accumulator.',
        'limitations': LIMITATIONS}
    if args.plan:
        print(json.dumps(plan, indent=2)); return
    work = args.work.resolve()
    require(not str(work).startswith(('/eos/', '/afs/')), 'Use local scratch work directory')
    require(not work.exists(), 'Work directory already exists')
    work.mkdir(parents=True)
    save(work/'plan.json', plan)
    ROOT = load_root()
    start = time.monotonic()
    output = work / ('ANFullchainNominal_'+args.card+'_'+args.fold+'.root')
    pending = output.with_suffix('.root.partial')
    destination = open_root(ROOT, pending, 'CREATE')
    accumulators, first_card, invariant, fixed_metadata, hist_schema, source_reports = {}, None, None, None, {}, []
    checked_receipts = set()
    expected_event_bins = None
    try:
        for number,row in enumerate(records):
            receipt = Path(row['receipt_path'])
            require(row['url'] == remote_url(row['path']), 'Source URL/path identity differs')
            receipt_url = remote_url(receipt)
            if str(receipt) not in checked_receipts:
                if args.local_stage:
                    require(sha256(receipt) == row['receipt_sha256'], 'Source receipt hash differs')
                else:
                    local_receipt = work/'receipt.json'
                    require(not local_receipt.exists(), 'Staged receipt already exists')
                    transfer(receipt_url,local_receipt,args.transfer_timeout)
                    require(sha256(local_receipt) == row['receipt_sha256'], 'Source receipt hash differs')
                    local_receipt.unlink()
                checked_receipts.add(str(receipt))
            local = work / 'source.root'
            require(not local.exists(), 'Staged source already exists')
            if args.local_stage:
                shutil.copyfile(row['path'], local)
            else:
                transfer(row['url'],local,args.transfer_timeout)
            require(local.stat().st_size == row['size_bytes'] and sha256(local) == row['sha256'], 'Staged source size/SHA256 differs')
            f = open_root(ROOT, local)
            try:
                source_card = read_card(f);check_card(source_card,args.card)
                current_invariant = {k:v for k,v in source_card.items() if k not in RUNTIME_CARD_KEYS}
                statuses = read_statuses(ROOT, f)
                require(all(v is not None for v in statuses.values()), 'Missing fixed nominal status metadata')
                if first_card is None:
                    first_card, invariant, fixed_metadata = source_card, current_invariant, statuses
                    d = destination.mkdir('JCard');d.cd()
                    source_directory = f.GetDirectory('JCard')
                    for name in unique_keys(source_directory):
                        obj = selected_object(ROOT, source_directory, name)
                        require(obj.Write(name,ROOT.TObject.kOverwrite)>0, 'JCard copy failed')
                        restore_ownership(ROOT, source_directory, obj)
                        del obj
                    del source_directory
                    destination.cd()
                    for name in STATUS_KEYS:
                        obj = selected_object(ROOT,f,name)
                        require(obj.Write(name,ROOT.TObject.kOverwrite)>0,'Status copy failed')
                        restore_ownership(ROOT,f,obj)
                        del obj
                require(current_invariant == invariant, 'Invariant native JCard differs')
                require(statuses == fixed_metadata, 'Nominal status metadata differs')
                report = {'index':row['index'],'fold':row['fold'],'source_path':row['path'],
                    'source_sha256':row['sha256'],'source_receipt_sha256':row['receipt_sha256'],
                    'expected_raw_events':row['expected_raw_events'],
                    'runtime_card':{k:v for k,v in source_card.items() if k in RUNTIME_CARD_KEYS},'histograms':{}}
                for name in (*NATIVE_KEYS,'inclusiveJet','nEvents'):
                    obj = selected_object(ROOT,f,name)
                    current_schema = schema(obj)
                    if name == 'energyEnergyCorrelator':require(obj.InheritsFrom('THnBase') and obj.GetNdimensions()==7, 'Nominal EEC must retain seven native axes')
                    if name == 'jetPtUnfoldingCovariance':require(obj.InheritsFrom('THnBase') and obj.GetNdimensions()==5, 'Inclusive covariance must retain five native axes')
                    if name not in accumulators:
                        if name == 'inclusiveJet':accumulators[name] = ROOT.ANNominalReduce.Sum(obj,True)
                        else:accumulators[name] = ROOT.ANNominalReduce.Sum(obj)
                        hist_schema[name] = current_schema
                    require(current_schema == hist_schema[name], 'Selected native histogram schema differs: '+name)
                    if name == 'nEvents':
                        bins = [float(obj.GetBinContent(i)) for i in range(obj.GetNcells())]
                        require(bins[1] == row['expected_raw_events'], 'Source raw event count differs from A/B receipt')
                        if expected_event_bins is None:expected_event_bins = [0.]*len(bins)
                        expected_event_bins = [a+b for a,b in zip(expected_event_bins,bins)]
                        report['n_events_bins'] = bins
                    else:
                        summary = list(ROOT.ANNominalReduce.Summary(obj))
                        report['histograms'][name] = dict(zip(('entries','sum_content','sum_absolute_content','sum_error2','allocated_bins'),summary))
                    accumulators[name].Add(obj)
                    restore_ownership(ROOT,f,obj)
                    del obj;gc.collect()
                source_reports.append(report)
            finally:
                f.Close();del f;local.unlink();gc.collect()
            print(json.dumps({'stage':'SOURCE_SUMMED','card':args.card,'fold':args.fold,'done':number+1,'total':len(records),'max_rss_MiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024}),flush=True)
        accumulator_bytes = sum(int(a.Bytes()) for a in accumulators.values())
        require(accumulator_bytes <= 3*1024**3, 'Total selected accumulators exceed 3 GiB guard')
        destination.cd()
        for name,accumulator in accumulators.items():
            if name == 'inclusiveJet':obj=accumulator.Jet('inclusiveJetPtCentrality')
            elif name == 'nEvents':obj=accumulator.Events(name)
            else:obj=accumulator.Sparse(name,name+';precision promoted from source float cells')
            ROOT.SetOwnership(obj,True)  # Factories allocate private, unregistered objects.
            accumulator.Check(obj)
            require(obj.Write(obj.GetName(),ROOT.TObject.kOverwrite)>0, 'Selected output write failed')
            ROOT.SetOwnership(obj,True)
            del obj;gc.collect()
        provenance = {'format':'ANFullchainNominal-v2','plan':plan,
            'precision':'Native sparse float contents are summed in long double and serialized as THnSparseD; native axes, flows, entries and Sumw2 retained.',
            'inclusiveJet_projection':'Sum every allocated native inclusiveJet bin over phi, eta, etaCM and flavor, retaining native jet pT and centrality axes and flow cells.',
            'selected_native_schema':hist_schema,'canonical_card':first_card,
            'invariant_card':invariant,'fixed_status_metadata':fixed_metadata,
            'sources':source_reports,'memory_lifetime_policy':'Read-only const C++ interfaces; explicitly own unregistered source objects through final foreign call; source status read once via keys; private output factories explicitly owned.',
            'limits':{'accumulator_bytes':accumulator_bytes,'per_key_guard_bytes':2*1024**3,'total_guard_bytes':3*1024**3},
            'limitations':LIMITATIONS}
        require(ROOT.TObjString(json.dumps(provenance,sort_keys=True,allow_nan=False)).Write('ANFullchainProvenance',ROOT.TObject.kOverwrite)>0,'Provenance write failed')
        destination.Close()
        check = open_root(ROOT,pending)
        try:
            require(read_card(check) == first_card, 'Canonical output card readback differs')
            for name,accumulator in accumulators.items():
                output_name = 'inclusiveJetPtCentrality' if name == 'inclusiveJet' else name
                obj=selected_object(ROOT,check,output_name);accumulator.Check(obj)
                if name == 'nEvents':
                    actual=[float(obj.GetBinContent(i))for i in range(obj.GetNcells())]
                    require(actual == expected_event_bins,'Output event cut counters differ')
                restore_ownership(ROOT,check,obj)
                del obj;gc.collect()
            expected_keys = {*NATIVE_KEYS,'inclusiveJetPtCentrality','nEvents','JCard',*STATUS_KEYS,'ANFullchainProvenance'}
            require(set(unique_keys(check)) == expected_keys,'Unexpected or missing selected output keys')
        finally:check.Close()
        pending.rename(output)
        report={'status':'SMOKE_PASS_NO_PUBLICATION' if args.max_inputs else 'PASS_SELECTED_NOMINAL',
            'artifact':str(output),'artifact_sha256':sha256(output),'artifact_size_bytes':output.stat().st_size,
            'input_count':len(records),'source_files':len(records),'raw_events':sum(r['expected_raw_events']for r in records),
            'scope':'PARTIAL_SMOKE' if args.max_inputs else 'FULL_STATISTICS_RAW_MC',
            'kind':'RecoReco' if args.card == CARDS[0] else 'GenGen',
            'card_id':args.card,'fold':args.fold,'inventory_sha256':args.inventory_sha256,
            'code_sha256':code_sha256,'root_version':ROOT.gROOT.GetVersion(),
            'accumulator_bytes':accumulator_bytes,'per_key_cells':{k:int(a.CellCount())for k,a in accumulators.items()},
            'max_rss_MiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
            'elapsed_seconds':time.monotonic()-start,'n_events_bins':expected_event_bins,
            'validation_scope':'Every retained native dense/allocated sparse cell, flow cells, long-double content/Sumw2 sums, entries, axes, nominal card, status metadata, source SHA256 and receipts, A/B and Reco/Gen source partition identities; serialized ROOT readback.',
            'provenance':provenance}
        require(sha256(__file__) == code_sha256, 'Reducer code changed during execution')
        save(work/'validation.json',report)
        print(json.dumps({k:v for k,v in report.items()if k!='provenance'}),flush=True)
    finally:
        if destination.IsOpen():destination.Close()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inventory',type=Path,required=True)
    p.add_argument('--inventory-sha256',required=True)
    p.add_argument('--card',choices=CARDS,required=True)
    p.add_argument('--fold',choices=('A','B'),required=True)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--max-inputs',type=int,default=0,help='Explicit partial smoke count, 0 means complete selected fold')
    p.add_argument('--local-stage',action='store_true',help='Mounted input staging for explicit partial smoke only')
    p.add_argument('--transfer-timeout',type=int,default=180,help='Fail the single transfer without retry if it exceeds this many seconds')
    p.add_argument('--plan',action='store_true',help='Review inventory and print exact scope without reading source ROOT files')
    args=p.parse_args()
    require(0<=args.max_inputs<=817,'Invalid partial input count')
    require(30<=args.transfer_timeout<=600,'Transfer timeout must be 30..600 seconds')
    require(not args.local_stage or args.max_inputs>0,'Mounted local staging is smoke-only')
    run(args)


if __name__=='__main__':
    main()
