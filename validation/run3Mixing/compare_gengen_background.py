#!/usr/bin/env python3
"""Compare raw GenGen all-cone ROOT outputs, including flow bins and sumw2.

Run in a ROOT/PyROOT environment. Sparse iteration and error access use compiled
C++ with explicit Long64_t indices to avoid PyROOT overload ambiguities. This
checks retained histogram parity, not event identity or physics qualification.
"""
import argparse
import json
import math
import sys
import traceback
from pathlib import Path


PAIRINGS = (
    "JJ", "JR", "RR", "JM1", "M1M1", "JM2", "M1M2", "M2M2",
    "JP1", "P1P1", "JP2", "P1P2", "P2P2",
)
REQUIRED = (
    "energyEnergyCorrelator", "inclusiveJet", "eventQA/jetExposure",
    "eventQA/eventCoverage", "eventQA/inputStatus",
    "eventQA/selectedActivityWeighted", "eventQA/eventActivity",
)
OPTIONAL_COMMON = ("eventQA/jetVetoEventCounts",)
CARD_KEYS = ("DataType", "McCorrelationType", "BackgroundMethods", "SubeventCut",
             "WeightExponent", "CentralityBinEdges", "JetPtBinEdgesEEC",
             "TrackPtBinEdgesEEC", "MinPairTrackPt", "MinTrackPtCut",
             "MinJetPtCut", "MaxJetPtCut", "FilledHistograms", "SkipCovarianceMatrix",
             "MaxEventsPerFile", "EventMatchForMixing", "BinnedMixing", "MegaSkimMixing")

CPP = r'''
#include <THnSparse.h>
#include <TH1.h>
#include <TVectorT.h>
#include <cmath>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
namespace GenGenBackgroundComparison {
inline std::vector<double> CardValues(TObject* object) {
  std::vector<double> values;
  // Older PyROOT pythonizations impose zero-based [] bounds even for these
  // one-based saved vectors. Access the original C++ operator explicitly.
  if(auto* vector=dynamic_cast<TVectorT<float>*>(object)) {
    for(int index=vector->GetLwb();index<=vector->GetUpb();++index)
      values.push_back((*vector)[index]);
  } else if(auto* vector=dynamic_cast<TVectorT<double>*>(object)) {
    for(int index=vector->GetLwb();index<=vector->GetUpb();++index)
      values.push_back((*vector)[index]);
  } else throw std::runtime_error(std::string("Unsupported saved card vector type: ")+object->ClassName());
  return values;
}
struct Result {
  Long64_t referenceBins=0, candidateBins=0, mismatches=0;
  double referenceEntries=0, candidateEntries=0;
  std::vector<std::string> examples;
};
inline void Note(Result& out, const std::string& message) {
  ++out.mismatches;
  if(out.examples.size()<20) out.examples.push_back(message);
}
inline std::string Key(const std::vector<int>& coordinates) {
  std::ostringstream out;
  out << '[';
  for(size_t i=0;i<coordinates.size();++i) out << (i ? "," : "") << coordinates[i];
  out << ']';
  return out.str();
}
inline void Values(Result& out, const std::string& key, double a, double b,
                   double a2, double b2) {
  if(!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(a2)||!std::isfinite(b2)
     ||a!=b||a2!=b2) {
    std::ostringstream message;
    message.precision(17);
    message << key << " content " << a << " vs " << b
            << "; error2 " << a2 << " vs " << b2;
    Note(out,message.str());
  }
}
using Bins=std::map<std::vector<int>, std::pair<double,double>>;
inline bool Mixed(const std::vector<int>& coordinates) {
  return coordinates.size()==7 && coordinates[4]>=4 && coordinates[4]<=8;
}
inline Bins CollapsedMixed(THnSparse* histogram) {
  Bins result;
  std::vector<int> coordinates(histogram->GetNdimensions());
  for(Long64_t index=0;index<histogram->GetNbins();++index) {
    const double value=histogram->GetBinContent(index,coordinates.data());
    if(!Mixed(coordinates)) continue;
    const double error2=histogram->GetBinError2(index);
    coordinates[5]=0;
    auto& target=result[coordinates];
    target.first+=value; target.second+=error2;
  }
  return result;
}
inline Result Sparse(THnSparse* reference, THnSparse* candidate, bool originFix) {
  Result out;
  out.referenceBins=reference->GetNbins();out.candidateBins=candidate->GetNbins();
  out.referenceEntries=reference->GetEntries();out.candidateEntries=candidate->GetEntries();
  if(out.referenceEntries!=out.candidateEntries) Note(out,"GetEntries differs");
  if(reference->GetNdimensions()!=candidate->GetNdimensions()) {
    Note(out,"Sparse dimensions differ");return out;
  }
  std::vector<int> coordinates(reference->GetNdimensions());
  for(Long64_t index=0;index<reference->GetNbins();++index) {
    const double value=reference->GetBinContent(index,coordinates.data());
    if(originFix && Mixed(coordinates)) continue;
    const Long64_t other=candidate->GetBin(coordinates.data(),false);
    if(other<0) {Note(out,"Missing candidate coordinate "+Key(coordinates));continue;}
    Values(out,Key(coordinates),value,candidate->GetBinContent(other),
           reference->GetBinError2(index),candidate->GetBinError2(other));
  }
  for(Long64_t index=0;index<candidate->GetNbins();++index) {
    candidate->GetBinContent(index,coordinates.data());
    if(originFix && Mixed(coordinates)) continue;
    if(reference->GetBin(coordinates.data(),false)<0)
      Note(out,"Extra candidate coordinate "+Key(coordinates));
  }
  if(originFix) {
    const auto first=CollapsedMixed(reference),second=CollapsedMixed(candidate);
    for(const auto& item:first) {
      const auto other=second.find(item.first);
      if(other==second.end()) {Note(out,"Missing collapsed coordinate "+Key(item.first));continue;}
      Values(out,"Collapsed "+Key(item.first),item.second.first,other->second.first,
             item.second.second,other->second.second);
    }
    for(const auto& item:second)
      if(first.count(item.first)==0) Note(out,"Extra collapsed coordinate "+Key(item.first));
  }
  return out;
}
inline double DenseError2(TH1* histogram, int index) {
  if(histogram->GetSumw2N()) return histogram->GetSumw2()->At(index);
  const double error=histogram->GetBinError(index);return error*error;
}
inline Result Dense(TH1* reference, TH1* candidate) {
  Result out;
  out.referenceBins=reference->GetNcells();out.candidateBins=candidate->GetNcells();
  out.referenceEntries=reference->GetEntries();out.candidateEntries=candidate->GetEntries();
  if(out.referenceEntries!=out.candidateEntries) Note(out,"GetEntries differs");
  if(out.referenceBins!=out.candidateBins) {Note(out,"Dense cell counts differ");return out;}
  for(int index=0;index<reference->GetNcells();++index)
    Values(out,std::to_string(index),reference->GetBinContent(index),candidate->GetBinContent(index),
           DenseError2(reference,index),DenseError2(candidate,index));
  return out;
}
struct Cell {
  int pairing=0,powerBin=0,origin=0;
  Long64_t allocatedBins=0,nonzeroBins=0;
  double sumw=0,sumw2=0;
};
struct Summary {
  std::vector<Cell> cells;
  Long64_t invalidNumericBins=0,purityViolations=0;
  std::vector<std::string> purityExamples;
};
inline Summary EEC(THnSparse* histogram) {
  Summary out;
  if(histogram->GetNdimensions()!=7) return out;
  std::map<std::tuple<int,int,int>,Cell> cells;
  std::vector<int> coordinates(7);
  for(Long64_t index=0;index<histogram->GetNbins();++index) {
    const double value=histogram->GetBinContent(index,coordinates.data());
    const double error2=histogram->GetBinError2(index);
    const int pairing=coordinates[4]-1,origin=coordinates[5]-1,powerBin=coordinates[6];
    auto& cell=cells[std::make_tuple(pairing,powerBin,origin)];
    cell.pairing=pairing;cell.origin=origin;cell.powerBin=powerBin;
    ++cell.allocatedBins;cell.nonzeroBins+=(value!=0 || error2!=0);
    cell.sumw+=value;cell.sumw2+=error2;
    if(!std::isfinite(value)||!std::isfinite(error2)||error2<0) ++out.invalidNumericBins;
    const bool donorOnly=pairing==4||pairing==6||pairing==7;
    const bool signalDonor=pairing==3||pairing==5;
    if((value!=0 || error2!=0) && ((donorOnly && origin!=3)
       ||(signalDonor && origin!=1 && origin!=3))) {
      ++out.purityViolations;
      if(out.purityExamples.size()<20) out.purityExamples.push_back(Key(coordinates));
    }
  }
  for(const auto& item:cells) out.cells.push_back(item.second);
  return out;
}
}
'''


def axis_report(axis):
    count = int(axis.GetNbins())
    return dict(title=str(axis.GetTitle()), bins=count,
                edges=[float(axis.GetBinLowEdge(index)) for index in range(1, count + 2)],
                labels=[str(axis.GetBinLabel(index)) for index in range(1, count + 1)])


def axes(histogram):
    if histogram.InheritsFrom("THnSparse"):
        return [axis_report(histogram.GetAxis(index))
                for index in range(histogram.GetNdimensions())]
    return [axis_report(getattr(histogram, name)())
            for name in ("GetXaxis", "GetYaxis", "GetZaxis")[:histogram.GetDimension()]]


def card_report(helper, handle, object_metadata):
    result = {}
    for name in CARD_KEYS:
        vector = handle.Get("JCard/" + name)
        if not vector:
            result[name] = None
            object_metadata[name] = dict(present=False)
            continue
        object_metadata[name] = dict(present=True, root_class=str(vector.ClassName()))
        if not hasattr(vector, "GetLwb"):
            raise TypeError("Expected saved vector for JCard/{}; found {}".format(
                name, vector.ClassName()))
        object_metadata[name].update(lower_bound=int(vector.GetLwb()),
                                     upper_bound=int(vector.GetUpb()), rows=int(vector.GetNrows()))
        result[name] = [float(value) for value in helper.CardValues(vector)]
    return result


def result_report(result):
    return dict(reference_bins=int(result.referenceBins), candidate_bins=int(result.candidateBins),
                reference_entries=float(result.referenceEntries),
                candidate_entries=float(result.candidateEntries),
                mismatches=int(result.mismatches), examples=[str(value) for value in result.examples])


def eec_summary(helper, histogram):
    result = helper.EEC(histogram)
    powers = int(histogram.GetAxis(6).GetNbins())
    cells = {}
    for cell in result.cells:
        cells[int(cell.pairing), int(cell.powerBin), int(cell.origin)] = dict(
            allocated_bins=int(cell.allocatedBins), nonzero_bins=int(cell.nonzeroBins),
            sumw=float(cell.sumw), sumw2=float(cell.sumw2))
    channels = []
    for pairing, label in enumerate(PAIRINGS):
        for power_bin in range(1, powers + 1):
            origins = {str(origin): cells.get((pairing, power_bin, origin), dict(
                allocated_bins=0, nonzero_bins=0, sumw=0., sumw2=0.)) for origin in range(4)}
            channels.append(dict(pairing=pairing, label=label, power_bin=power_bin,
                                 origins=origins,
                                 populated_origins=[int(origin) for origin, values in origins.items()
                                                    if values['nonzero_bins']]))
    flows = [dict(pairing=pairing, power_bin=power_bin, origin=origin, **value)
             for (pairing, power_bin, origin), value in sorted(cells.items())
             if pairing not in range(13) or power_bin not in range(1, powers + 1)
             or origin not in range(4)]
    return dict(channels=channels, flow_categories=flows,
                invalid_numeric_bins=int(result.invalidNumericBins),
                pure_donor_origin_violations=int(result.purityViolations),
                pure_donor_origin_examples=[str(value) for value in result.purityExamples],
                note="Power bins are indices; numerical exponents belong to the saved JCard. "
                     "Allocated/nonzero bin counts are not pair-fill counts.")


def finite_json(value):
    """Keep failure reports writable when malformed input contains NaN/Inf."""
    if isinstance(value, float) and not math.isfinite(value):
        return repr(value)
    if isinstance(value, dict):
        return {key: finite_json(item) for key, item in value.items()}
    if isinstance(value, list):
        return [finite_json(item) for item in value]
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--origin-fix", action="store_true",
                        help="Collapse only mixed-cone origin categories; other origins stay exact")
    parser.add_argument("--require-pure-donors", action="store_true",
                        help="Require candidate donor-only pairs to be HH and signal-donor pairs PH/HH")
    args = parser.parse_args(argv)
    if args.report.exists():
        parser.error("Refusing to overwrite report: " + str(args.report))
    report = dict(status="FAIL", reference=args.reference, candidate=args.candidate,
                  origin_fix=args.origin_fix, require_pure_donors=args.require_pure_donors,
                  comparison="Exact contents, sumw2, entries and coordinates; flow bins included",
                  scope="Histogram parity only. Does not establish donor identities, matching quality, "
                        "event independence, uncertainty coverage, or generator normalization.",
                  histograms={}, failures=[])
    files = []
    try:
        import ROOT
        ROOT.gROOT.SetBatch(True)
        report['root_version'] = str(ROOT.gROOT.GetVersion())
        if not ROOT.gInterpreter.Declare(CPP):
            raise RuntimeError("Failed to compile explicit C++ ROOT comparison helper")
        helper = ROOT.GenGenBackgroundComparison
        for name in (args.reference, args.candidate):
            handle = ROOT.TFile.Open(name, "READ")
            if not handle or handle.IsZombie():
                raise RuntimeError("Cannot open ROOT input: " + name)
            files.append(handle)
        report['card_objects'] = dict(reference={}, candidate={})
        report['cards'] = {}
        for role, handle in zip(('reference', 'candidate'), files):
            report['cards'][role] = card_report(helper, handle, report['card_objects'][role])
        first_powers = report['cards']['reference']['WeightExponent']
        second_powers = report['cards']['candidate']['WeightExponent']
        if first_powers != second_powers:
            report['failures'].append("Saved WeightExponent definitions differ")
        names = list(REQUIRED)
        names.extend(name for name in OPTIONAL_COMMON if any(handle.Get(name) for handle in files))
        for name in names:
            first, second = (handle.Get(name) for handle in files)
            if not first or not second:
                report['failures'].append("Missing required/common histogram: " + name)
                continue
            if first.InheritsFrom("THnSparse") != second.InheritsFrom("THnSparse"):
                report['failures'].append("Histogram types differ: " + name)
                continue
            first_axes, second_axes = axes(first), axes(second)
            item = dict(reference_class=str(first.ClassName()), candidate_class=str(second.ClassName()),
                        reference_axes=first_axes, candidate_axes=second_axes)
            # Axis titles are documentary; numeric edges and category labels must match.
            axes_equal = ([{k: v for k, v in axis.items() if k != 'title'} for axis in first_axes]
                          == [{k: v for k, v in axis.items() if k != 'title'} for axis in second_axes])
            item['axes_equal'] = axes_equal
            report['histograms'][name] = item
            if not axes_equal:
                report['failures'].append("Axis binning/labels differ: " + name)
                continue
            if first.InheritsFrom("THnSparse"):
                compared = helper.Sparse(first, second, args.origin_fix and name == "energyEnergyCorrelator")
            elif first.InheritsFrom("TH1") and second.InheritsFrom("TH1"):
                compared = helper.Dense(first, second)
            else:
                report['failures'].append("Unsupported histogram type: " + name)
                continue
            item.update(result_report(compared))
            if item['mismatches']:
                report['failures'].append("Histogram mismatch: " + name)
            if name == "energyEnergyCorrelator":
                if len(first_axes) != 7 or first_axes[4]['bins'] != 13 or first_axes[5]['bins'] != 4:
                    report['failures'].append("Unexpected EEC layout; expected seven axes, 13 pairings, four origins")
                    continue
                item['reference_summary'] = eec_summary(helper, first)
                item['candidate_summary'] = eec_summary(helper, second)
                if any(item[key]['invalid_numeric_bins'] for key in ('reference_summary', 'candidate_summary')):
                    report['failures'].append("Nonfinite EEC contents/errors or negative error2")
                if args.require_pure_donors and item['candidate_summary']['pure_donor_origin_violations']:
                    report['failures'].append("Candidate mixed-cone origin purity failed")
        report['status'] = "FAIL" if report['failures'] else "PASS"
    except Exception as error:
        report['failures'].append(type(error).__name__ + ": " + str(error))
        report['unexpected_exception_traceback'] = traceback.format_exc()
        print(report['unexpected_exception_traceback'], file=sys.stderr, end="")
    finally:
        for handle in files:
            handle.Close()
    args.report.parent.mkdir(parents=True, exist_ok=True)
    with args.report.open("x") as stream:
        json.dump(finite_json(report), stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(json.dumps(dict(status=report['status'], report=str(args.report), failures=report['failures'])))
    return 0 if report['status'] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
