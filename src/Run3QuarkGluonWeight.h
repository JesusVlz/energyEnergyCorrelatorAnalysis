#ifndef EEC_RUN3_QUARK_GLUON_WEIGHT_H
#define EEC_RUN3_QUARK_GLUON_WEIGHT_H

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

namespace EECRun3Flavor {

enum class PartonCategory {
  kUnclassified = 0,
  kQuark = 1,
  kGluon = 2
};

struct CoherentUnfoldingWeights {
  double recoWeight = 1.0;
  double genWeight = 1.0;
  double responseWeight = 1.0;
  double companionWeight = 1.0;
};

inline PartonCategory ClassifyPartonFlavor(int partonFlavor) {
  const int absFlavor = std::abs(partonFlavor);
  if (absFlavor >= 1 && absFlavor <= 6) {
    return PartonCategory::kQuark;
  }
  if (absFlavor == 21) {
    return PartonCategory::kGluon;
  }
  return PartonCategory::kUnclassified;
}

inline void ValidateQuarkGluonWeightConfig(
    double quarkWeight,
    double gluonWeight,
    bool isRealData,
    bool isRun3System,
    bool hasExplicitKeys) {
  if (!std::isfinite(quarkWeight) || quarkWeight <= 0.0) {
    throw std::invalid_argument("Run3QuarkJetWeight must be finite and strictly positive.");
  }
  if (!std::isfinite(gluonWeight) || gluonWeight <= 0.0) {
    throw std::invalid_argument("Run3GluonJetWeight must be finite and strictly positive.");
  }
  const bool active = (std::abs(quarkWeight - 1.0) > 1e-12) || (std::abs(gluonWeight - 1.0) > 1e-12);
  if (!isRun3System && hasExplicitKeys) {
    throw std::invalid_argument(
        "Run3QuarkJetWeight and Run3GluonJetWeight are supported on Run-3 MC (DataType 10 or 12) only.");
  }
  if (isRealData && active) {
    throw std::invalid_argument(
        "Run3QuarkJetWeight and Run3GluonJetWeight require MC (DataType 10 or 12); keep unity on real data.");
  }
}

inline double EvaluateQuarkGluonWeight(
    int partonFlavor,
    double quarkWeight,
    double gluonWeight,
    bool isActive,
    bool isRealData) {
  if (!isActive || isRealData) {
    return 1.0;
  }
  switch (ClassifyPartonFlavor(partonFlavor)) {
    case PartonCategory::kQuark:
      return quarkWeight;
    case PartonCategory::kGluon:
      return gluonWeight;
    case PartonCategory::kUnclassified:
    default:
      return 1.0;
  }
}

inline CoherentUnfoldingWeights ComputeCoherentUnfoldingWeights(
    bool coherentRun3Weight,
    int jetPtWeightConfiguration,
    double recoJetPt,
    double genJetPt,
    double minTruthJetPtCut,
    double weightAtRecoPt,
    double weightAtGenPt,
    double jetFlavorWeight) {
  CoherentUnfoldingWeights out;
  out.companionWeight = jetFlavorWeight;
  if (coherentRun3Weight) {
    const double wJet = ((genJetPt >= minTruthJetPtCut) ? weightAtGenPt : weightAtRecoPt) * jetFlavorWeight;
    out.recoWeight = wJet;
    out.genWeight = wJet;
    out.responseWeight = wJet;
  } else {
    const double baseReco = (jetPtWeightConfiguration == 2) ? 1.0 : weightAtRecoPt;
    const double baseGen = weightAtGenPt;
    const double baseResp = (jetPtWeightConfiguration == 2) ? weightAtGenPt : (weightAtRecoPt * weightAtGenPt);
    out.recoWeight = baseReco * jetFlavorWeight;
    out.genWeight = baseGen * jetFlavorWeight;
    out.responseWeight = baseResp * jetFlavorWeight;
  }
  (void)recoJetPt;
  return out;
}

inline std::string ValidateRun3SmearingPath(
    const std::string& smearingPath,
    bool isRealData,
    const char* keyName,
    const char* fallbackHint,
    bool requireExistingFile = true) {
  if (isRealData) {
    throw std::invalid_argument(
        std::string("Run-3 OO/ppRef EEC smearing is MC-only; real data must use ") + fallbackHint + ".");
  }
  if (smearingPath.empty()) {
    throw std::invalid_argument(
        std::string("Run-3 OO/ppRef EEC smearing requires dedicated response inputs (") + keyName +
        "); use " + fallbackHint + ".");
  }
  if (smearingPath.find("ppMC2017_") != std::string::npos ||
      smearingPath.find("PbPbMC2018_") != std::string::npos ||
      smearingPath.find("2017") != std::string::npos ||
      smearingPath.find("2018") != std::string::npos) {
    throw std::invalid_argument(
        std::string("Run-3 OO/ppRef ") + keyName +
        " rejects legacy Run-2 2017/2018 smearing payloads: " + smearingPath);
  }
  if (requireExistingFile) {
    std::ifstream smStream(smearingPath);
    if (!smStream.good()) {
      throw std::invalid_argument(std::string("Missing ") + keyName + ": " + smearingPath);
    }
  }
  return smearingPath;
}

} // namespace EECRun3Flavor

#endif
