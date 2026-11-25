#!/usr/bin/env python3
"""Project an authoritative OO or pp reference MC artifact, retaining stored bins.

Use separately for __all__, A and B artifacts; this tool never combines folds.
The ordinary standard projector supplies QA and response products. By default
the existing raw EEC manager then replaces EEC spectra without stabilization.
"""
import argparse
from array import array
import datetime as dt
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import sys
import traceback

REPO = Path(__file__).resolve().parents[1]
PAIR_NAMES = ('SignalConePair', 'SignalReflectedConePair', 'ReflectedConePair',
              'SignalMixedConePair', 'MixedConePair', 'SignalSecondMixedConePair',
              'MixedMixedConePair', 'SecondMixedConePair', 'SignalPerpendicularConePair',
              'PerpendicularConePair', 'SignalSecondPerpendicularConePair',
              'PerpendicularPerpendicularConePair', 'SecondPerpendicularConePair')
EEC_NAMES = ('energyEnergyCorrelator', 'energyEnergyCorrelatorEfficiencyVariationPlus',
             'energyEnergyCorrelatorEfficiencyVariationMinus',
             'energyEnergyCorrelatorPairEfficiencyVariationPlus',
             'energyEnergyCorrelatorPairEfficiencyVariationMinus')

CPP = r'''
#include <TH1.h>
#include <TH2.h>
#include <THnBase.h>
#include <TVectorT.h>
#include <TDirectory.h>
#include <TKey.h>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <map>
namespace Run3MCProjectionAudit {
std::vector<double> Values(TObject* o) {
  std::vector<double> v;
  if(auto* p=dynamic_cast<TVectorT<float>*>(o))
    for(int i=p->GetLwb();i<=p->GetUpb();++i)v.push_back((*p)[i]);
  else if(auto* p=dynamic_cast<TVectorT<double>*>(o))
    for(int i=p->GetLwb();i<=p->GetUpb();++i)v.push_back((*p)[i]);
  else throw std::runtime_error("Missing or non-vector card value");
  return v;
}
bool Close(double a,double b) {return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=1e-8+2e-8*std::max(std::abs(a),std::abs(b));}
void Axis(TAxis* a,TAxis* b) {
  if(a->GetNbins()!=b->GetNbins())throw std::runtime_error("Axis bin count differs");
  for(int i=1;i<=a->GetNbins()+1;++i)
    if(!Close(a->GetBinLowEdge(i),b->GetBinLowEdge(i)))throw std::runtime_error("Axis edges differ");
}
Long64_t Compare(TH1* a,TH1* b) {
  if(!a||!b||a->GetDimension()!=b->GetDimension()||a->GetNcells()!=b->GetNcells())
    throw std::runtime_error("Missing histogram or differing dimensions");
  Axis(a->GetXaxis(),b->GetXaxis());
  if(a->GetDimension()>1)Axis(a->GetYaxis(),b->GetYaxis());
  if(a->GetDimension()>2)Axis(a->GetZaxis(),b->GetZaxis());
  for(int i=0;i<a->GetNcells();++i)
    if(!Close(a->GetBinContent(i),b->GetBinContent(i))||!Close(a->GetBinError(i),b->GetBinError(i)))
      throw std::runtime_error(std::string("Content/error mismatch: ")+a->GetName()+" bin "+std::to_string(i));
  return a->GetNcells();
}
std::vector<Long64_t> Finite(TDirectory* d) {
  Long64_t hist=0,bins=0; TIter next(d->GetListOfKeys());
  while(auto* key=dynamic_cast<TKey*>(next())) {
    std::unique_ptr<TObject> o(key->ReadObj());
    if(auto* child=dynamic_cast<TDirectory*>(o.get())) {auto n=Finite(child);hist+=n[0];bins+=n[1];}
    else if(auto* h=dynamic_cast<TH1*>(o.get())) {
      ++hist;
      if(!std::isfinite(h->GetEntries())||h->GetEntries()<0)throw std::runtime_error("Invalid entries");
      for(int i=0;i<h->GetNcells();++i) {
        ++bins;
        if(!std::isfinite(h->GetBinContent(i))||!std::isfinite(h->GetBinError(i))||h->GetBinError(i)<0)
          throw std::runtime_error(std::string("Nonfinite histogram: ")+h->GetName());
      }
    } else if(auto* h=dynamic_cast<THnBase*>(o.get())) {
      ++hist;
      if(!std::isfinite(h->GetEntries())||h->GetEntries()<0)throw std::runtime_error("Invalid sparse entries");
      for(Long64_t i=0;i<h->GetNbins();++i) {
        ++bins; double v=h->GetBinContent(i),e=h->GetBinError2(i);
        if(!std::isfinite(v)||!std::isfinite(e)||e<0)throw std::runtime_error("Nonfinite sparse bin");
      }
    }
  }
  return {hist,bins};
}
Long64_t Slice(THnBase* raw,TH1* actual,int x,int y,
               const std::vector<int>& axes,const std::vector<int>& lo,const std::vector<int>& hi,bool density=false) {
  if(!raw||!actual)throw std::runtime_error("Missing raw/projected slice");
  for(int i=0;i<raw->GetNdimensions();++i)raw->GetAxis(i)->SetRange(0,0);
  for(size_t i=0;i<axes.size();++i)raw->GetAxis(axes[i])->SetRange(lo[i],hi[i]);
  std::unique_ptr<TH1> expected(y<0 ? static_cast<TH1*>(raw->Projection(x,"E")) : static_cast<TH1*>(raw->Projection(y,x,"E")));
  expected->SetDirectory(nullptr);
  if(density)expected->Scale(1.,"width");
  return Compare(actual,expected.get());
}
Long64_t LegacyJetResponse(THnBase* raw,TH2* actual,double low,double high) {
  if(!raw||!actual)throw std::runtime_error("Missing matched jet response");
  std::vector<double> value(actual->GetNcells(),0),error2(actual->GetNcells(),0);
  std::vector<int> co(raw->GetNdimensions());
  int lo=raw->GetAxis(3)->FindFixBin(low),hi=raw->GetAxis(3)->FindFixBin(high)-1;
  for(Long64_t b=0;b<raw->GetNbins();++b){
    double v=raw->GetBinContent(b,co.data());
    if(co[3]<lo||co[3]>hi||co[0]<1||co[0]>raw->GetAxis(0)->GetNbins()||
       co[1]<1||co[1]>raw->GetAxis(1)->GetNbins())continue;
    int d=actual->FindBin(raw->GetAxis(1)->GetBinCenter(co[1]),raw->GetAxis(0)->GetBinCenter(co[0]));
    value[d]+=v;error2[d]+=raw->GetBinError2(b);
  }
  for(int b=0;b<actual->GetNcells();++b)
    if(!Close(actual->GetBinContent(b),value[b])||!Close(actual->GetBinError(b),std::sqrt(error2[b])))
      throw std::runtime_error("Rebinned matched jet response differs from native regular-axis sum");
  return actual->GetNcells();
}
Long64_t Exact(TObject* a,TObject* b) {
  if(!a||!b||std::string(a->ClassName())!=b->ClassName())throw std::runtime_error("Missing/changed copied QA object");
  if(auto* x=dynamic_cast<TDirectory*>(a)) {
    auto* y=dynamic_cast<TDirectory*>(b);Long64_t checked=0;TIter next(x->GetListOfKeys());
    while(auto* key=dynamic_cast<TKey*>(next()))checked+=Exact(x->Get(key->GetName()),y->Get(key->GetName()));
    return checked;
  }
  if(auto* x=dynamic_cast<TH1*>(a)) {
    auto* y=dynamic_cast<TH1*>(b);
    if(x->GetEntries()!=y->GetEntries())throw std::runtime_error("Copied QA entries differ");
    Compare(x,y);
    for(int i=0;i<x->GetNcells();++i)if(x->GetBinContent(i)!=y->GetBinContent(i)||x->GetBinError(i)!=y->GetBinError(i))
      throw std::runtime_error("Copied QA bins differ");
    return x->GetNcells();
  }
  if(auto* x=dynamic_cast<THnBase*>(a)) {
    auto* y=dynamic_cast<THnBase*>(b);
    if(x->GetNbins()!=y->GetNbins()||x->GetNdimensions()!=y->GetNdimensions()||x->GetEntries()!=y->GetEntries())
      throw std::runtime_error("Copied sparse schema/entries differ");
    for(int d=0;d<x->GetNdimensions();++d)Axis(x->GetAxis(d),y->GetAxis(d));
    std::vector<int> xc(x->GetNdimensions()),yc(x->GetNdimensions());
    for(Long64_t i=0;i<x->GetNbins();++i)
      if(x->GetBinContent(i,xc.data())!=y->GetBinContent(i,yc.data())||xc!=yc||x->GetBinError2(i)!=y->GetBinError2(i))
        throw std::runtime_error("Copied sparse bins differ");
    return x->GetNbins();
  }
  if(std::string(a->GetTitle())!=b->GetTitle())throw std::runtime_error("Copied metadata title differs");
  return 1;
}
Long64_t EEC(THnBase* raw,TDirectory* out,const std::string& name,
             const std::vector<double>& c,const std::vector<double>& j,const std::vector<double>& t,
             const std::vector<int>& pairs,const std::vector<std::string>& names,int powerBin,bool standard,bool truthOrigins,bool originsAvailable) {
  if(!raw||raw->GetNdimensions()!=7)throw std::runtime_error("Expected seven-axis Run-3 MC EEC");
  const int nc=c.size()-1,nj=j.size()-1,nt=t.size()-1,nd=raw->GetAxis(0)->GetNbins()+2;
  // Index every projected cell, including all origins and the integrated-jet selection.
  const size_t count=size_t(nc)*nt*(nj+1)*pairs.size()*5;
  std::vector<TH1*> h(count,nullptr);std::vector<double> value(count*nd,0),error2(count*nd,0);
  auto slot=[&](int C,int T,int J,int P,int S){return ((((size_t(C)*nt+T)*(nj+1)+J)*pairs.size()+P)*5+S);};
  for(int C=0;C<nc;++C)for(int T=0;T<nt;++T)for(int J=0;J<=nj;++J)
    for(size_t P=0;P<pairs.size();++P)for(int S=originsAvailable?0:4;S<5;++S){
      std::string key=name+"/"+names[P]+"/"+name+names[P]+"_C"+std::to_string(C)+"T"+std::to_string(T);
      if(J<nj)key+="J"+std::to_string(J);if(S<4)key+="S"+std::to_string(S);
      auto* a=dynamic_cast<TH1*>(out->Get(key.c_str()));if(!a)throw std::runtime_error("Missing EEC: "+key);
      Axis(a->GetXaxis(),raw->GetAxis(0));h[slot(C,T,J,P,S)]=a;
    }
  std::vector<int> cb,jb,tb;
  for(double x:c)cb.push_back(raw->GetAxis(3)->FindFixBin(x));
  for(double x:j)jb.push_back(raw->GetAxis(1)->FindFixBin(x));
  for(double x:t)tb.push_back(raw->GetAxis(2)->FindFixBin(x));
  int co[7];
  for(Long64_t b=0;b<raw->GetNbins();++b){
    double v=raw->GetBinContent(b,co),e=raw->GetBinError2(b);
    if(co[6]!=powerBin)continue;
    int C=-1,J=nj,P=-1;for(int z=0;z<nc;++z)if(co[3]>=cb[z]&&co[3]<cb[z+1])C=z;
    for(int z=0;z<nj;++z)if(co[1]>=jb[z]&&co[1]<jb[z+1])J=z;
    for(size_t z=0;z<pairs.size();++z)if(co[4]==pairs[z]+1)P=z;
    if(C<0||P<0)continue;
    for(int T=0;T<nt;++T)if(co[2]>=tb[T]&&co[2]<=raw->GetAxis(2)->GetNbins()+1){
      for(int JJ:{J,nj}){
        if(J==nj&&JJ==nj){ /* handled once below */ }
        auto add=[&](int S){size_t q=slot(C,T,JJ,P,S)*nd+co[0];value[q]+=v;error2[q]+=e;};
        add(4);int S=co[5]-1;
        if(S>=0&&S<4){if(pairs[P]!=1&&(S==1||S==2)){add(1);add(2);}else add(S);}
        if(J==nj)break;
      }
    }
  }
  Long64_t checked=0;
  for(int C=0;C<nc;++C)for(int T=0;T<nt;++T)for(int J=0;J<=nj;++J)
    for(size_t P=0;P<pairs.size();++P)for(int S=originsAvailable?0:4;S<5;++S){
      size_t q=slot(C,T,J,P,S);auto* a=h[q];double scale=1;size_t from=q;
      // Ordinary OO stabilization changes only total RR/MM spectra, never OO origins.
      if(standard&&J<nj&&S==4&&(pairs[P]==2||pairs[P]==4||pairs[P]==6||pairs[P]==7)){
        int lo=a->FindBin(.008),hi=a->FindBin(.39);double target=0,den=0;size_t inc=slot(C,T,nj,P,S);
        for(int d=lo;d<=hi;++d){target+=value[q*nd+d];den+=value[inc*nd+d];}
        if(target>0){from=inc;scale=target/den;}
      }
      for(int d=0;d<nd;++d){double width=a->GetBinWidth(d);
        double v=value[from*nd+d]*scale/width,e=std::sqrt(error2[from*nd+d])*std::abs(scale)/width;
        if(!Close(a->GetBinContent(d),v)||!Close(a->GetBinError(d),e))
          throw std::runtime_error(std::string("EEC raw aggregation mismatch: ")+a->GetName()+" bin "+std::to_string(d));
        if(!standard&&truthOrigins&&S==4){
          double sum=0,variance=0;
          for(int origin=0;origin<4;++origin){
            if(pairs[P]!=1&&origin==2)continue;
            auto* component=h[slot(C,T,J,P,origin)];
            sum+=component->GetBinContent(d);variance+=std::pow(component->GetBinError(d),2);
          }
          if(!Close(a->GetBinContent(d),sum)||!Close(a->GetBinError(d),std::sqrt(variance)))
            throw std::runtime_error(std::string("EEC unique-origin sum does not close: ")+a->GetName()+" bin "+std::to_string(d));
        }
        ++checked;
      }
    }
  return checked;
}
}
'''


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def values(ROOT, file, name, directory='JCard'):
    return list(ROOT.Run3MCProjectionAudit.Values(file.Get(directory + '/' + name)))


def mask_from_card(bits, skip_covariance):
    mapping = {1: 1, 2: 2, 4: 12, 8: 240, 16: 256, 32: 1536,
               64: 6144, 128: 40960, 256: 16384}
    if bits & ~511:
        raise ValueError('Unknown FilledHistograms bits: ' + str(bits))
    result = sum(projected for native, projected in mapping.items() if bits & native)
    if not skip_covariance and bits & (16 | 128):
        result |= 65536
    return result


def opened(ROOT, path, mode='READ'):
    file = ROOT.TFile.Open(str(path), mode)
    if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
        raise ValueError('Invalid or recovered ROOT file: ' + str(path))
    return file


def copy_directory(ROOT, source, target):
    for key in source.GetListOfKeys():
        obj = key.ReadObj()
        if obj.InheritsFrom('TDirectory'):
            child = target.GetDirectory(key.GetName()) or target.mkdir(key.GetName())
            copy_directory(ROOT, obj, child)
        else:
            target.cd()
            obj.Write(key.GetName(), ROOT.TObject.kOverwrite)


def raw_eec(ROOT, input_path, output_path, power, mask):
    source = opened(ROOT, input_path)
    card = ROOT.EECCard(source)
    manager = ROOT.EECHistogramManager(source, card)
    ROOT.SetOwnership(card, False)  # EECHistogramManager deletes the card it owns.
    for bit, setter in ((256, 'SetLoadEnergyEnergyCorrelators'),
                        (512, 'SetLoadEnergyEnergyCorrelatorsEfficiencyVariationPlus'),
                        (512, 'SetLoadEnergyEnergyCorrelatorsEfficiencyVariationMinus'),
                        (1024, 'SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus'),
                        (1024, 'SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus')):
        getattr(manager, setter)(bool(mask & bit))
    manager.SetLoadedWeightExponent(power)
    for setter in (manager.SetCentralityBins, manager.SetJetPtBinsEEC, manager.SetTrackPtBinsEEC):
        setter(True, 0, array('d', [0.]), True)
    manager.LoadRawEnergyEnergyCorrelators()
    manager.Write(str(output_path), 'UPDATE')
    del manager, card
    source.Close()


def validate(ROOT, source, output, metadata, power, mask, mode):
    helper = ROOT.Run3MCProjectionAudit
    for name in ('CentralityBinEdges', 'JetPtBinEdgesEEC', 'TrackPtBinEdgesEEC', 'TrackPtBinEdges',
                 'DataType', 'McCorrelationType'):
        if values(ROOT, output, name) != metadata[name]:
            raise ValueError('Projection changed card field ' + name)
    if values(ROOT, output, 'WeightExponent') != [float(power)]:
        raise ValueError('Projected exponent is not a single selected power')
    if values(ROOT, output, 'WeightExponent', 'InputJCard') != metadata['WeightExponent']:
        raise ValueError('Original multi-power metadata was lost')
    nc, nj, nt = (len(metadata[k]) - 1 for k in ('CentralityBinEdges', 'JetPtBinEdgesEEC', 'TrackPtBinEdgesEEC'))
    pairs = [0]
    background = int(metadata['BackgroundMethods'][0])
    if background & 1: pairs += [1, 2]
    if background & 4: pairs += [3, 4, 5, 6, 7]
    if background & 2: pairs += [8, 9, 10, 11, 12]
    names = [PAIR_NAMES[i] for i in pairs]
    pbin = metadata['WeightExponent'].index(float(power)) + 1
    origins_available = metadata['DataType'] == [10.]
    truth_origins = origins_available and int(metadata['McCorrelationType'][0]) in (1, 3)
    eec_checks = 0
    for index, name in enumerate(EEC_NAMES):
        bit = 256 if index == 0 else 512 if index < 3 else 1024
        if mask & bit:
            eec_checks += int(helper.EEC(source.Get(name), output, name,
                metadata['CentralityBinEdges'], metadata['JetPtBinEdgesEEC'], metadata['TrackPtBinEdgesEEC'],
                pairs, names, pbin, mode == 'standard', truth_origins, origins_available))
    slice_checks, slice_histograms = 0, 0

    def family(raw_name, output_name, x, y, ca, ta=None, ja=None, pa=None):
        nonlocal slice_checks, slice_histograms
        raw = source.Get(raw_name)
        if not raw: raise ValueError('Missing native response ' + raw_name)
        for c in range(nc):
            for j in (range(nj) if ja is not None else [None]):
                for t in (range(nt) if ta is not None else [None]):
                    axes = [ca]
                    lows = [raw.GetAxis(ca).FindFixBin(metadata['CentralityBinEdges'][c])]
                    highs = [raw.GetAxis(ca).FindFixBin(metadata['CentralityBinEdges'][c+1]) - 1]
                    if ta is not None:
                        axes.append(ta); lows.append(raw.GetAxis(ta).FindFixBin(metadata['TrackPtBinEdgesEEC'][t])); highs.append(raw.GetAxis(ta).GetNbins()+1)
                    if ja is not None:
                        axes.append(ja); lows.append(raw.GetAxis(ja).FindFixBin(metadata['JetPtBinEdgesEEC'][j])); highs.append(raw.GetAxis(ja).FindFixBin(metadata['JetPtBinEdgesEEC'][j+1])-1)
                    if pa is not None and raw.GetNdimensions() > pa and len(metadata['WeightExponent']) > 1:
                        axes.append(pa); lows.append(pbin); highs.append(pbin)
                    suffix = f'_C{c}' + (f'J{j}' if j is not None else '') + (f'T{t}' if t is not None else '')
                    path = output_name + '/' + output_name + suffix
                    actual = output.Get(path)
                    if not actual: raise ValueError('Missing projected slice ' + path)
                    slice_checks += int(helper.Slice(raw, actual, x, y, axes, lows, highs))
                    slice_histograms += 1

    if mask & 16384:
        for name in ('particlesCloseToTracks', 'tracksWithMatchedParticle'):
            family(name, name, 0, -1, 3, 2, 1)
        family('particleDeltaRResponseMatrix', 'particleDeltaRResponseMatrix', 0, 1, 4, 3, 2)
        family('particlePtResponseMatrix', 'particlePtResponseMatrix', 0, 1, 4, 3, 2, 6)
        family('particlePtResponseMatrix', 'particlePairPtClosure', 5, -1, 4, 3, 2, 6)
    if mask & 8192:
        for name in ('jetPtUnfoldingMeasured', 'jetPtUnfoldingTruth'):
            family(name, name, 0, -1, 2, 1, pa=3)
        family('jetPtUnfoldingResponse', 'jetPtUnfoldingResponse', 0, 1, 3, 2, pa=4)
    if mask & 65536:
        family('jetPtUnfoldingCovariance', 'jetPtUnfoldingCovariance', 0, 1, 3, 2, pa=4)
    if mask & 32768:
        for name in ('oneDimensionalJetPtUnfoldingMeasured', 'oneDimensionalJetPtUnfoldingTruth'):
            family(name, name, 0, -1, 1)
        family('oneDimensionalJetPtUnfoldingResponse', 'oneDimensionalJetPtUnfoldingResponse', 0, 1, 2)
    jet_checks = 0
    if mask & 2:
        raw = source.Get('inclusiveJet')
        ca = 4 if raw.GetNdimensions() >= 6 else 3
        for c in range(nc):
            lo = raw.GetAxis(ca).FindFixBin(metadata['CentralityBinEdges'][c])
            hi = raw.GetAxis(ca).FindFixBin(metadata['CentralityBinEdges'][c+1])-1
            slices = [('Pt', 0, -1), ('Phi', 1, -1), ('Eta', 2, -1), ('EtaPhi', 1, 2)]
            if ca == 4: slices.append(('EtaCM', 3, -1))
            for suffix, x, y in slices:
                actual = output.Get(f'inclusiveJet/inclusiveJet{suffix}_C{c}')
                jet_checks += int(helper.Slice(raw, actual, x, y, [ca], [lo], [hi], True))
    matched_jet_checks = 0
    if mask & 4096:
        for c in range(nc):
            matched_jet_checks += int(helper.LegacyJetResponse(source.Get('jetPtClosure'),
                output.Get(f'jetPtResponseMatrix/jetPtResponseMatrix_C{c}'),
                metadata['CentralityBinEdges'][c], metadata['CentralityBinEdges'][c+1]))
    copied_checks = 0
    for name in ('nEvents', 'eventQA', 'run3JetQA'):
        if source.Get(name): copied_checks += int(helper.Exact(source.Get(name), output.Get(name)))
    if source.Get('inclusiveJet'):
        copied_checks += int(helper.Exact(source.Get('inclusiveJet'), output.Get('NativeQA/inclusiveJet')))
    finite = list(helper.Finite(output))
    return dict(eec_bins_compared=eec_checks, response_bins_compared=slice_checks,
                eec_unique_origin_sum_bins=eec_checks//5 if mode == 'raw' and truth_origins else 0,
                truth_origin_decomposition=('GENERATOR_PARTICLES' if truth_origins else
                    'UNAVAILABLE_FOR_RECONSTRUCTED_TRACKS' if origins_available else 'NOT_APPLICABLE_TO_PP'),
                response_histograms_compared=slice_histograms,
                jet_bins_compared=jet_checks, matched_jet_response_bins_compared=matched_jet_checks,
                matched_jet_response_convention=('Legacy 50-500 GeV matrix; native jet-pT flow excluded by existing rebinning' if mask & 4096 else None),
                exact_native_qa_values_compared=copied_checks,
                finite_histograms=finite[0], finite_bins_including_flow=finite[1],
                centrality_intervals=nc, jet_intervals=nj, track_thresholds=nt,
                pairings=pairs if mask & 256 else [], origin_indices=([0, 1, 2, 3, 'total'] if origins_available else ['total']) if mask & 256 else [])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--category', choices=('auto', 'jetQA', 'jetResponse', 'pairResponse', 'unfolding', 'eec'), default='auto')
    parser.add_argument('--library', type=Path)
    parser.add_argument('--eec-mode', choices=('raw', 'standard'), default='raw')
    args = parser.parse_args()
    source_path = args.input.resolve(strict=True)
    outdir = args.output_dir.resolve()
    outdir.mkdir(parents=True, exist_ok=False)
    report = dict(status='RUNNING', input=str(source_path), input_sha256=sha256(source_path),
                  started_utc=dt.datetime.now(dt.timezone.utc).isoformat(), products=[],
                  eec_mode=args.eec_mode, driver_sha256=sha256(__file__))
    try:
        import ROOT
        ROOT.gROOT.SetBatch(True)
        ROOT.TH1.AddDirectory(False)
        if not ROOT.gInterpreter.Declare(CPP): raise RuntimeError('Cannot compile ROOT validation helpers')
        source = opened(ROOT, source_path)
        metadata = {name: values(ROOT, source, name) for name in (
            'DataType', 'McCorrelationType', 'WeightExponent', 'FilledHistograms', 'SkipCovarianceMatrix',
            'CentralityBinEdges', 'JetPtBinEdgesEEC', 'TrackPtBinEdgesEEC', 'TrackPtBinEdges',
            'BackgroundMethods', 'MatchJets')}
        if metadata['DataType'] not in ([10.], [12.]):
            raise ValueError('Expected OO MC DataType 10 or pp reference MC DataType 12')
        system = 'OOMC' if metadata['DataType'] == [10.] else 'ppMC'
        if system == 'ppMC' and metadata['CentralityBinEdges'] != [-1., 100.]:
            raise ValueError('The pp profile requires its stored inclusive activity interval [-1,100]')
        report['system'] = system
        bits = int(metadata['FilledHistograms'][0])
        category = ('pairResponse' if bits & 256 else 'unfolding' if bits & 128 else
                    'jetResponse' if bits == 67 and metadata['MatchJets'] == [1.] else
                    'jetQA' if bits in (3, 67) else 'eec')
        if args.category not in ('auto', category): raise ValueError('Requested category differs from saved card')
        mask = mask_from_card(bits, bool(metadata['SkipCovarianceMatrix'][0]))
        powers = [1] if category in ('jetQA', 'jetResponse') else [1, 2]
        if any(float(p) not in metadata['WeightExponent'] for p in powers):
            raise ValueError('Both requested energy powers must already exist in the native input')
        report.update(category=category, metadata=metadata, mask=mask, root_version=ROOT.gROOT.GetVersion(),
                      source_finite_scan=list(ROOT.Run3MCProjectionAudit.Finite(source)))
        source.Close()
        library = args.library.resolve(strict=True) if args.library else None
        if library is None:
            library = outdir/'standardManager.so'
            sources = [REPO/'plotting'/(name+'.cxx') for name in (
                'EECHistogramManager', 'EECCard', 'AlgorithmLibrary', 'EECBackgroundScale',
                'EECSignalToBackgroundUnfoldingScale', 'EECUnfoldConfiguration')]
            sources += [REPO/'src/ConfigurationCard.cxx', REPO/'src/EECHistograms.cxx']
            command = ['g++', '-shared', '-fPIC', '-O2', '-I'+str(REPO), *map(str, sources),
                *shlex.split(subprocess.check_output(['root-config', '--cflags', '--libs'], text=True)),
                '-lEG', '-o', str(library)]
            with (outdir/'build_manager.log').open('w') as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
            report['library_build_command'] = command
        report['library'] = str(library)
        for power in powers:
            stem = 'qa_processed' if category in ('jetQA', 'jetResponse') else f'n{power}_processed'
            product = outdir / (stem + '.root')
            scratch = outdir / ('build_n' + str(power))
            command = [sys.executable, str(REPO/'validation/run3Unfolding/project_response.py'),
                       str(source_path), str(product), '--power', str(power), '--mask', str(mask), '--scratch', str(scratch)]
            if library: command += ['--library', str(library)]
            with (outdir / (stem+'.log')).open('w') as log:
                subprocess.run(command, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True)
            if ROOT.gSystem.Load(str(library)) < 0: raise RuntimeError('Cannot load projection library')
            ROOT.gInterpreter.AddIncludePath(str(REPO/'plotting'))
            ROOT.gInterpreter.Declare('#include "EECHistogramManager.h"')
            if args.eec_mode == 'raw' and mask & (256 | 512 | 1024):
                raw_eec(ROOT, source_path, product, power, mask)
            source = opened(ROOT, source_path)
            output = opened(ROOT, product, 'UPDATE')
            extras = []
            for key in source.GetListOfKeys():
                name = key.GetName()
                obj = key.ReadObj()
                if name == 'JCard': continue
                if obj.InheritsFrom('TDirectory') and not output.GetKey(name):
                    copy_directory(ROOT, obj, output.mkdir(name)); extras.append(name)
                elif not obj.InheritsFrom('THnBase') and not output.GetKey(name):
                    output.cd(); obj.Write(name); extras.append(name)
            native = output.mkdir('NativeQA')
            if source.Get('inclusiveJet'):
                native.cd(); source.Get('inclusiveJet').Write('inclusiveJet')
            output.cd()
            ROOT.TObjString(json.dumps(dict(eec_mode=args.eec_mode, source_sha256=report['input_sha256'],
                scope='Projection only; no unfolding, background subtraction, normalization or physics qualification.',
                subevent_convention=('S1 and S2 duplicate PH+HP except JR; count the combined mixed origin once.'
                    if system == 'OOMC' else 'pp totals only; no embedded-background origin decomposition.'),
                stabilization='None' if args.eec_mode == 'raw' else 'Standard RR/MM total-shape stabilization; OO origin shapes remain raw.'))).Write('Run3MCProjection')
            output.Close()
            output = opened(ROOT, product)
            validation = validate(ROOT, source, output, metadata, power, mask, args.eec_mode)
            output.Close(); source.Close()
            report['products'].append(dict(path=str(product), sha256=sha256(product), power=power, mask=mask,
                library_sha256=sha256(library), preserved_extra_objects=extras, validation=validation,
                standard_projection_receipt=str(scratch/'projection_receipt.json'),
                final_hash_supersedes_standard_receipt=True))
            (outdir/'projection.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
            print(json.dumps(dict(status='POWER_VALIDATED', power=power, output=str(product))), flush=True)
        if sha256(source_path) != report['input_sha256']: raise ValueError('Input changed during projection')
        report['status'] = 'PASS'
        (outdir/'README.txt').write_text(
            system+' projection only. All stored activity, jet-pT and track-threshold bins are retained.\n'
            'No unfolding, background subtraction, shape normalization or response qualification was performed.\n'
            'Global __all__, A and B artifacts must be projected into separate directories; never combine train/validation folds.\n'
            'EEC mode: '+args.eec_mode+'. Raw mode uses the existing LoadRawEnergyEnergyCorrelators path without stabilization.\n'+
            ('OO: S0=PP; S1/S2 duplicate PH+HP except JR; S3=HH. Count mixed origin once.\n'
             if system == 'OOMC' else 'pp: totals only; no embedded-background origin decomposition.\n')+
            'InputJCard retains original metadata; JCard retains the selected power. eventQA/run3JetQA are copied unchanged.\n'
            'NativeQA/inclusiveJet retains raw exposure support. Embedded veto maps are payload snapshots, not event counts.\n'
            'JetQA with MatchJets=0 has empty closure/response objects and is not a qualified matched jet response.\n'
            'Pair matching is not pair efficiency; angle response repeats across powers. Response guard/flow bins are retained.\n'
            'Stored covariance is not certified event/joint cross-file covariance. Missing truth origins are not reconstructed.\n'
            'Authoritative post-update hashes and validation are in projection.json, superseding intermediate standard receipts.\n')
    except Exception as error:
        report.update(status='FAIL', error=repr(error), traceback=traceback.format_exc())
        raise
    finally:
        report['finished_utc'] = dt.datetime.now(dt.timezone.utc).isoformat()
        (outdir/'projection.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(status=report['status'], output_dir=str(outdir), mask=report['mask'], products=len(report['products']))))


if __name__ == '__main__':
    main()
