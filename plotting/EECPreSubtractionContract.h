#ifndef EECPRESUBTRACTIONCONTRACT_H
#define EECPRESUBTRACTIONCONTRACT_H

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace EECPreSubtractionContract {

struct PreSubtractionAuditSummary {
  int verifiedActiveJetBins = 0;
  int verifiedActiveCells = 0;
  int clippedTailCells = 0;
  double minSignedCount = 0.0;
  bool usedSecondMixedConeM22 = false;
};

struct OutlierBookkeepingResult {
  bool vetoedRecoJet = false;
  bool consumedMatchedGenJet = false;
  double measuredFill = 0.0;
  double responseFill = 0.0;
  double truthFill = 0.0;
  double missFill = 0.0;
};

inline bool IsValidMcDataType(int dataType){
  return dataType == 2 || dataType == 3 || dataType == 7 || dataType == 8 || dataType == 10 || dataType == 12;
}

inline bool IsVacuumPpMcDataType(int dataType){
  return dataType == 2 || dataType == 12;
}

inline bool IsHeavyIonMcDataType(int dataType){
  return dataType == 3 || dataType == 7 || dataType == 8 || dataType == 10;
}

/*
 * Resolve the effective response particle-origin selection and whether it satisfies
 * the pure-signal response contract required by PRE_UNFOLDING_MIXED_CONE.
 *
 * Cut encoding: 0 = subevent 0 (pure Pythia signal), 1 = subevent > 0 (UE only), 2 = inclusive (all subevents).
 */
inline int ResolveEffectiveResponseSubeventCut(
    bool hasExplicitResponseCut,
    int explicitResponseCut,
    bool hasGlobalSubeventCut,
    int globalSubeventCut,
    int responseDataType,
    bool* isPureSignalOut = nullptr){
  if(!IsValidMcDataType(responseDataType)){
    throw std::invalid_argument("Response provenance: invalid MC DataType " + std::to_string(responseDataType));
  }
  int effectiveCut = -1;
  bool isPureSignal = false;
  if(hasExplicitResponseCut){
    if(explicitResponseCut < 0 || explicitResponseCut > 2){
      throw std::invalid_argument("Response provenance: invalid UnfoldingResponseSubeventCut " + std::to_string(explicitResponseCut));
    }
    effectiveCut = explicitResponseCut;
    isPureSignal = (effectiveCut == 0);
  } else {
    if(!hasGlobalSubeventCut || globalSubeventCut < 0 || globalSubeventCut > 2){
      throw std::invalid_argument("Response provenance: missing UnfoldingResponseSubeventCut and valid SubeventCut");
    }
    effectiveCut = globalSubeventCut;
    // Heavy-ion MC with SubeventCut=2 and no explicit UnfoldingResponseSubeventCut=0 is an
    // inclusive HIJING+Pythia response and NEVER satisfies the pure-signal response contract.
    // Vacuum pp/ppRef MC (DataType 2 or 12) has no embedded HIJING subevents unless restricted to sube > 0.
    if(effectiveCut == 0){
      isPureSignal = true;
    } else if(IsVacuumPpMcDataType(responseDataType) && effectiveCut == 2){
      isPureSignal = true;
    } else {
      isPureSignal = false;
    }
  }
  if(isPureSignalOut) *isPureSignalOut = isPureSignal;
  return effectiveCut;
}

/*
 * Resolve whether PRE_UNFOLDING_MIXED_CONE is active and enforce strict compatibility
 * between the DATA background availability and the MC response particle-origin contract.
 */
inline bool ResolveSubtractionModeAndValidateContract(
    int preSubtractMixedMode,
    bool isRun3Data,
    bool isHeavyIonResponse,
    bool genJetsInData,
    bool dataHasAnyMixedCone,
    bool dataHasCompleteMixedCones,
    bool responseIsPureSignal,
    int effectiveResponseSubeventCut = -1){
  if(preSubtractMixedMode < -1 || preSubtractMixedMode > 1){
    throw std::invalid_argument("Invalid preSubtractMixedMode: expected -1 (auto), 0 (post), or 1 (pre)");
  }
  if(!genJetsInData && effectiveResponseSubeventCut == 1){
    throw std::invalid_argument(
      "unfoldEEChistograms: UE-only response selector (subevent cut = 1) cannot be used to unfold either PRE signal or POST inclusive spectra");
  }
  if(genJetsInData){
    if(preSubtractMixedMode > 0){
      throw std::invalid_argument("PRE_UNFOLDING_MIXED_CONE cannot be requested when unfolding is bypassed for generator jets");
    }
    return false;
  }
  if(preSubtractMixedMode > 0){
    if(!dataHasCompleteMixedCones){
      throw std::runtime_error("unfoldEEChistograms: preSubtractMixedMode=1 requested, but required mixed-cone histograms (JM1, JM2, M11, M12) are missing or malformed in active reco bins");
    }
    if(!responseIsPureSignal){
      throw std::invalid_argument("unfoldEEChistograms: PRE_UNFOLDING_MIXED_CONE requires a verified pure-signal response (UnfoldingResponseSubeventCut=0); supplied response is inclusive");
    }
    return true;
  }
  if(preSubtractMixedMode == 0){
    if(isHeavyIonResponse && (responseIsPureSignal || (effectiveResponseSubeventCut >= 0 && effectiveResponseSubeventCut != 2))){
      throw std::invalid_argument("unfoldEEChistograms: POST_UNFOLDING_K_SCALED unfolds inclusive Raw data and requires an inclusive heavy-ion response (subevent cut = 2)");
    }
    return false;
  }

  // Auto mode (-p -1): never infer response compatibility from DATA background availability alone.
  if(!isRun3Data){
    if(isHeavyIonResponse && (responseIsPureSignal || (effectiveResponseSubeventCut >= 0 && effectiveResponseSubeventCut != 2))){
      throw std::invalid_argument("unfoldEEChistograms: non-inclusive heavy-ion response requires explicit Run-3 -p 1 pre-subtraction with subevent cut = 0");
    }
    return false;
  }
  if(dataHasAnyMixedCone && !dataHasCompleteMixedCones){
    throw std::runtime_error("unfoldEEChistograms: partial or axis-mismatched mixed-cone histograms detected in active Run-3 reco bins");
  }
  if(dataHasCompleteMixedCones){
    if(!responseIsPureSignal){
      throw std::invalid_argument(
        "unfoldEEChistograms: Run-3 DATA contains mixed-cone histograms, but the supplied response is inclusive (lacks UnfoldingResponseSubeventCut=0). "
        "Supply a pure-signal response for PRE subtraction or pass -p 0 explicitly for legacy POST subtraction.");
    }
    return true;
  }
  if(isHeavyIonResponse && (responseIsPureSignal || (effectiveResponseSubeventCut >= 0 && effectiveResponseSubeventCut != 2))){
    throw std::invalid_argument("unfoldEEChistograms: pure-signal heavy-ion response requires complete mixed-cone histograms in DATA");
  }
  return false;
}

template <typename Hist1D>
inline void ValidateSameAxisAndFinite(const Hist1D* reference, const Hist1D* candidate, const std::string& context){
  if(!reference || !candidate){
    throw std::runtime_error("Missing required histogram in " + context);
  }
  const int nBins = reference->GetNbinsX();
  if(nBins <= 0 || candidate->GetNbinsX() != nBins){
    throw std::runtime_error("Mismatched histogram bin count in " + context);
  }
  for(int b = 1; b <= nBins; ++b){
    const double refLow = reference->GetBinLowEdge(b);
    const double candLow = candidate->GetBinLowEdge(b);
    const double refWidth = reference->GetBinWidth(b);
    const double candWidth = candidate->GetBinWidth(b);
    if(!std::isfinite(refLow) || !std::isfinite(candLow) || !std::isfinite(refWidth) || !std::isfinite(candWidth) ||
       refWidth <= 0.0 || std::abs(refLow - candLow) > 1e-6 || std::abs(refWidth - candWidth) > 1e-6){
      throw std::runtime_error("Mismatched or invalid histogram bin edges in " + context);
    }
    const double val = candidate->GetBinContent(b);
    const double err = candidate->GetBinError(b);
    if(!std::isfinite(val) || !std::isfinite(err) || err < 0.0){
      throw std::runtime_error("Nonfinite content or negative error in " + context);
    }
  }
}

/*
 * Preflight and subtract mixed-cone background for one active reconstructed jet-pT bin.
 *
 * Fails fast before unfolding if ANY required component (Raw, JM1, JM2, M11, M12) is null,
 * has mismatched axes, or contains nonfinite values, or if optional M22 presence changes across bins.
 * By default (allowTailTruncation == false), ANY negative Raw - B_mix cell in any active bin
 * (including sidebands) throws std::runtime_error rather than silently clipping to zero.
 */
template <typename Hist1D>
inline void PreflightAndSubtractMixedConeBin(
    const Hist1D* hRaw,
    const Hist1D* hJM1,
    const Hist1D* hJM2,
    const Hist1D* hM11,
    const Hist1D* hM22,
    const Hist1D* hM12,
    bool expectedHasM22,
    double jetPtLowerBound,
    double jetRadius,
    bool allowTailTruncation,
    const std::string& binLabel,
    std::vector<double>& netCountsOut,
    std::vector<double>& signedCountsOut,
    std::vector<double>& bgVarCountsOut,
    std::vector<double>& rawErrCountsOut,
    PreSubtractionAuditSummary& summary){
  if(!hRaw) throw std::runtime_error("Missing Raw SignalConePair histogram for " + binLabel);
  ValidateSameAxisAndFinite(hRaw, hRaw, binLabel + " [Raw]");
  ValidateSameAxisAndFinite(hRaw, hJM1, binLabel + " [SignalMixedConePair/JM1]");
  ValidateSameAxisAndFinite(hRaw, hJM2, binLabel + " [SignalSecondMixedConePair/JM2]");
  ValidateSameAxisAndFinite(hRaw, hM11, binLabel + " [MixedConePair/M11]");
  ValidateSameAxisAndFinite(hRaw, hM12, binLabel + " [MixedMixedConePair/M12]");
  const bool hasM22 = (hM22 != nullptr);
  if(hasM22 != expectedHasM22){
    throw std::runtime_error("Inconsistent SecondMixedConePair (M22) availability across active bins at " + binLabel);
  }
  if(hasM22){
    ValidateSameAxisAndFinite(hRaw, hM22, binLabel + " [SecondMixedConePair/M22]");
  }

  const int nBins = hRaw->GetNbinsX();
  netCountsOut.resize(nBins);
  signedCountsOut.resize(nBins);
  bgVarCountsOut.resize(nBins);
  rawErrCountsOut.resize(nBins);

  for(int b = 1; b <= nBins; ++b){
    const double binLow = hRaw->GetBinLowEdge(b);
    const double binWidth = hRaw->GetBinWidth(b);
    const double binUp = binLow + binWidth;
    const double rawCount = hRaw->GetBinContent(b) * binWidth;
    const double rawErrCount = hRaw->GetBinError(b) * binWidth;

    const double jm1 = hJM1->GetBinContent(b), ejm1 = hJM1->GetBinError(b);
    const double jm2 = hJM2->GetBinContent(b), ejm2 = hJM2->GetBinError(b);
    const double m11 = hM11->GetBinContent(b), em11 = hM11->GetBinError(b);
    const double m12 = hM12->GetBinContent(b), em12 = hM12->GetBinError(b);

    double bgDensity = 0.0;
    double bgDensityVar = 0.0;
    if(hasM22){
      const double m22 = hM22->GetBinContent(b), em22 = hM22->GetBinError(b);
      bgDensity = 0.5 * (jm1 + jm2) + 0.5 * (m11 + m22) - m12;
      bgDensityVar = 0.25 * (ejm1 * ejm1 + ejm2 * ejm2 + em11 * em11 + em22 * em22) + em12 * em12;
    } else {
      bgDensity = 0.5 * (jm1 + jm2) + m11 - m12;
      bgDensityVar = 0.25 * (ejm1 * ejm1 + ejm2 * ejm2) + em11 * em11 + em12 * em12;
    }

    const double bgCount = bgDensity * binWidth;
    const double signedNet = rawCount - bgCount;
    const double bgVarCount = bgDensityVar * binWidth * binWidth;
    if(!std::isfinite(signedNet) || !std::isfinite(bgVarCount) || bgVarCount < 0.0){
      throw std::runtime_error("Nonfinite subtracted count or background variance at " + binLabel + " bin " + std::to_string(b));
    }

    if(summary.verifiedActiveCells == 0 || signedNet < summary.minSignedCount){
      summary.minSignedCount = signedNet;
    }
    summary.verifiedActiveCells++;

    double netCount = signedNet;
    if(signedNet < -1e-15){
      const bool inPhysicalReportingOrSidebandCone = (jetPtLowerBound < 300.0) && (binUp <= jetRadius + 1e-4);
      if(!allowTailTruncation || inPhysicalReportingOrSidebandCone){
        std::ostringstream oss;
        oss << "Negative pre-subtracted Raw - B_mix cell at " << binLabel
            << " deltaRBin=" << b << " [" << binLow << ", " << binUp << "]"
            << " (rawCount=" << rawCount << ", bgCount=" << bgCount << ", signedNet=" << signedNet << "). "
            << (inPhysicalReportingOrSidebandCone
                ? "Negative signal inside physical jet cone (<300 GeV, deltaR<=R) is rejected."
                : "Pass explicit tail-truncation flag (-n 1) only when outer/overflow tail clipping is intended.");
        throw std::runtime_error(oss.str());
      }
      netCount = 0.0;
      summary.clippedTailCells++;
    } else if(signedNet < 0.0){
      netCount = 0.0;
    }

    netCountsOut[b - 1] = netCount;
    signedCountsOut[b - 1] = signedNet;
    bgVarCountsOut[b - 1] = bgVarCount;
    rawErrCountsOut[b - 1] = rawErrCount;
  }

  summary.verifiedActiveJetBins++;
  summary.usedSecondMixedConeM22 = hasM22;
}

/*
 * Prevent in-place / partial updates from mixing PRE and POST subtraction orders or
 * incompatible HandleFakes / response provenance inside a single ROOT output file.
 */
inline void ValidateOutputFileUpdateContract(
    const std::string& existingFileOrderTag,
    const std::string& existingFamilyOrderTag,
    bool existingHasHandleFakes,
    bool existingHandleFakes,
    const std::string& existingResponseTag,
    const std::string& newOrderTag,
    bool newHandleFakes,
    const std::string& newResponseTag,
    bool existingHasDistinctFamily = false,
    int existingDistinctFamily = -1,
    int requestedFamily = 0){
  if(existingHasDistinctFamily){
    throw std::runtime_error(
      "Refusing in-place multi-family update in existing output file (existing family=" +
      std::to_string(existingDistinctFamily) + ", requested family=" + std::to_string(requestedFamily) +
      "); write each EEC family to its own unfolded output file.");
  }
  if(!existingFileOrderTag.empty() && existingFileOrderTag != newOrderTag){
    throw std::runtime_error(
      "Refusing to mix incompatible BackgroundSubtractionOrder in existing output file (existing=" +
      existingFileOrderTag + ", requested=" + newOrderTag + "); specify a separate -o output file.");
  }
  if(!existingFamilyOrderTag.empty() && existingFamilyOrderTag != newOrderTag){
    throw std::runtime_error(
      "Refusing to overwrite family with incompatible BackgroundSubtractionOrder (existing=" +
      existingFamilyOrderTag + ", requested=" + newOrderTag + "); specify a separate -o output file.");
  }
  if(existingHasHandleFakes && existingHandleFakes != newHandleFakes){
    throw std::runtime_error(
      "Refusing to mix incompatible HandleFakes settings in existing output file; specify a separate -o output file.");
  }
  if(!existingResponseTag.empty() && !newResponseTag.empty() && existingResponseTag != newResponseTag){
    throw std::runtime_error(
      "Refusing to mix different UnfoldingResponse files in existing output file; specify a separate -o output file.");
  }
}

inline bool ResolveVerifiedFamilyPreSubtractionFlag(
    const std::string& fileOrderTag,
    const std::string& familyOrderTag,
    bool hasFamilyVerifiedParam,
    int familyVerifiedParam){
  if(!fileOrderTag.empty() && !familyOrderTag.empty() && fileOrderTag != familyOrderTag){
    throw std::runtime_error(
      "Corrupted unfolding provenance: file-level BackgroundSubtractionOrder (" + fileOrderTag +
      ") disagrees with family-level tag (" + familyOrderTag + ")");
  }
  if(fileOrderTag == "PRE_UNFOLDING_MIXED_CONE" || familyOrderTag == "PRE_UNFOLDING_MIXED_CONE"){
    if(familyOrderTag != "PRE_UNFOLDING_MIXED_CONE" || !hasFamilyVerifiedParam || familyVerifiedParam != 1){
      throw std::runtime_error(
        "PRE_UNFOLDING_MIXED_CONE requires both family-level BackgroundSubtractionOrder_family<N>=PRE_UNFOLDING_MIXED_CONE and explicit PreSubtractionVerified_family<N>=1");
    }
    return true;
  }
  const std::string effective = !familyOrderTag.empty() ? familyOrderTag : fileOrderTag;
  if(effective.empty() || effective == "POST_UNFOLDING_K_SCALED"){
    return false;
  }
  throw std::runtime_error("Unknown BackgroundSubtractionOrder metadata value: " + effective);
}

/*
 * Exact mirror of EECAnalyzer.cxx embedded-outlier reco veto + generator-loop miss bookkeeping,
 * demonstrating that a vetoed matched reco jet is NEVER deleted from fhUnfoldingTruth (T),
 * but retained once in fhUnfoldingTruth as an unmeasured reconstruction miss.
 */
inline OutlierBookkeepingResult EvaluateOutlierVetoBookkeeping(
    double genPt,
    double jetPt,
    double evPtHat,
    double genMinPtCut,
    double recoMinPtCut,
    bool hasMatchedGen,
    bool rejectEmbeddedOutlierJets,
    double pairWeight){
  OutlierBookkeepingResult out;
  const double matchedGenPt = hasMatchedGen ? genPt : -1.0;
  if(jetPt >= recoMinPtCut){
    if(rejectEmbeddedOutlierJets){
      if(evPtHat > 0.0 && ((matchedGenPt < genMinPtCut && jetPt > 3.5 * evPtHat) || jetPt > 4.0 * evPtHat)){
        out.vetoedRecoJet = true;
      }
      if(matchedGenPt >= genMinPtCut && jetPt > 2.5 * matchedGenPt){
        out.vetoedRecoJet = true;
      }
    }
    if(!out.vetoedRecoJet){
      out.consumedMatchedGenJet = hasMatchedGen;
      out.measuredFill = pairWeight;
      if(matchedGenPt >= genMinPtCut){
        out.responseFill = pairWeight;
        out.truthFill = pairWeight;
      }
    }
  }
  // Generator-level jet loop fills unconsumed selected truth jets once as misses:
  if(hasMatchedGen && !out.consumedMatchedGenJet && genPt >= genMinPtCut){
    out.truthFill += pairWeight;
  }
  out.missFill = out.truthFill - out.responseFill;
  return out;
}

} // namespace EECPreSubtractionContract

#endif
