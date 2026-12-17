#ifndef EEC_RUN3_PAIR_TABLE_SANITIZER_H
#define EEC_RUN3_PAIR_TABLE_SANITIZER_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace EECRun3Pair {

// Sanitize a 32-bin Run-3 track-pair efficiency histogram (stored content = normalized reco/gen = 1/corr)
// using its companion raw unweighted _genPairs and _recoPairs counts:
//   1. De-bias single-bin pThat-weight spikes that poisoned the [0.10, 0.40) control integral alpha
//      across remaining valid control bins (when control has >= 100 raw gen pairs and >= 3 valid bins).
//   2. Reject small-angle (sqrt(drLo * drHi) < 0.10) pThat-weight outlier cells where weighted 1/ratio
//      diverges from unweighted control-normalized (ctrlReco/ctrlGen)/(reco/gen) by |log(w/unw)| > 0.18.
//   3. Enforce physical small-angle residual bounds: [0.85, 1.18] in the transition zone
//      0.035 <= drLo (drGeom < 0.10), [0.40, 2.50] for drLo >= 0.007, and [0.20, 5.00] for drLo < 0.007.
//   4. Enforce the AN-2023/081 Sec. 7.5.1 control-normalization plateau and >0.4 asymptote
//      (sqrt(drLo * drHi) >= 0.10): residual pair efficiency after 3D single-track corrections is unity
//      when the cell's control region is supported (and NaN when unsupported).
//
// Strictly idempotent: applying SanitizePairBins32 a second time to an already-sanitized array is an exact no-op.
inline bool SanitizePairBins32(
    const double* drLo,
    const double* drHi,
    const double* genPairs,
    const double* recoPairs,
    double* ratioInOut,
    int* validInOut) {
  if (!drLo || !drHi || !ratioInOut || !validInOut) return false;
  constexpr int kNBins = 32;
  const double nan = std::numeric_limits<double>::quiet_NaN();

  double corr[kNBins];
  double drGeom[kNBins];
  bool isCtrl[kNBins];
  bool isPlateau[kNBins];

  for (int b = 0; b < kNBins; ++b) {
    drGeom[b] = (drLo[b] > 0.0 && drHi[b] > 0.0) ? std::sqrt(drLo[b] * drHi[b]) : 0.0;
    isCtrl[b] = (drGeom[b] >= 0.10 && drGeom[b] < 0.40);
    isPlateau[b] = (drGeom[b] >= 0.10);

    const bool ok = (validInOut[b] == 1) && std::isfinite(ratioInOut[b]) && (ratioInOut[b] > 0.0);
    const double c = ok ? (1.0 / ratioInOut[b]) : nan;
    corr[b] = (std::isfinite(c) && c >= 0.2 && c <= 5.0) ? c : nan;
  }

  bool alreadyPlateau = true;
  bool anyFiniteCtrl = false;
  int nCtrlBins = 0;
  for (int b = 0; b < kNBins; ++b) {
    if (!isCtrl[b]) continue;
    ++nCtrlBins;
    if (std::isfinite(corr[b])) {
      anyFiniteCtrl = true;
      if (std::abs(corr[b] - 1.0) > 1e-12) alreadyPlateau = false;
    } else {
      alreadyPlateau = false;
    }
  }
  if (nCtrlBins == 0) alreadyPlateau = false;

  bool ctrlSupported = anyFiniteCtrl;
  if (genPairs && recoPairs) {
    double ctrlGp = 0.0;
    double ctrlRp = 0.0;
    for (int b = 0; b < kNBins; ++b) {
      if (isCtrl[b]) {
        ctrlGp += genPairs[b];
        ctrlRp += recoPairs[b];
      }
    }

    double unwCorr[kNBins];
    for (int b = 0; b < kNBins; ++b) unwCorr[b] = nan;
    if (ctrlGp >= 20.0 && ctrlRp >= 20.0) {
      ctrlSupported = true;
      const double ctrlUnw = ctrlRp / ctrlGp;
      for (int b = 0; b < kNBins; ++b) {
        if (genPairs[b] >= 10.0 && recoPairs[b] >= 1.0) {
          unwCorr[b] = ctrlUnw / (recoPairs[b] / genPairs[b]);
        }
      }
    }

    if (!alreadyPlateau && ctrlGp >= 100.0) {
      std::vector<double> ctrlRatios;
      ctrlRatios.reserve(10);
      for (int b = 0; b < kNBins; ++b) {
        if (isCtrl[b] && std::isfinite(corr[b]) && std::isfinite(unwCorr[b]) && unwCorr[b] > 0.0) {
          ctrlRatios.push_back(corr[b] / unwCorr[b]);
        }
      }
      if (ctrlRatios.size() >= 3) {
        std::sort(ctrlRatios.begin(), ctrlRatios.end());
        const size_t mid = ctrlRatios.size() / 2;
        const double alphaBias = (ctrlRatios.size() % 2 == 1)
            ? ctrlRatios[mid]
            : 0.5 * (ctrlRatios[mid - 1] + ctrlRatios[mid]);
        if (std::isfinite(alphaBias) && alphaBias > 0.0 && std::abs(std::log(alphaBias)) > 0.05) {
          for (int b = 0; b < kNBins; ++b) {
            if (std::isfinite(corr[b])) corr[b] /= alphaBias;
          }
        }
      }
    }

    for (int b = 0; b < kNBins; ++b) {
      if (!isPlateau[b] && std::isfinite(corr[b])) {
        const double denom = std::isfinite(unwCorr[b]) ? std::max(unwCorr[b], 1e-6) : nan;
        if (!std::isfinite(denom) || std::abs(std::log(corr[b] / denom)) > 0.18) {
          corr[b] = nan;
        }
      }
    }
  }

  for (int b = 0; b < kNBins; ++b) {
    if (!isPlateau[b] && std::isfinite(corr[b])) {
      if (drLo[b] >= 0.035 && (corr[b] < 0.85 || corr[b] > 1.18)) {
        corr[b] = nan;
      } else if (drLo[b] >= 0.007 && (corr[b] < 0.4 || corr[b] > 2.5)) {
        corr[b] = nan;
      } else if (corr[b] < 0.2 || corr[b] > 5.0) {
        corr[b] = nan;
      }
    }
  }

  for (int b = 0; b < kNBins; ++b) {
    if (isPlateau[b]) {
      corr[b] = ctrlSupported ? 1.0 : nan;
    }
  }

  bool changed = false;
  for (int b = 0; b < kNBins; ++b) {
    const int newValid = (std::isfinite(corr[b]) && corr[b] > 0.0) ? 1 : 0;
    const double newRatio = (newValid == 1) ? (1.0 / corr[b]) : nan;
    if (newValid != validInOut[b]) {
      changed = true;
    } else if (newValid == 1 && std::abs(newRatio - ratioInOut[b]) > 1e-15) {
      changed = true;
    }
    validInOut[b] = newValid;
    ratioInOut[b] = newRatio;
  }
  return changed;
}

}  // namespace EECRun3Pair

#endif
