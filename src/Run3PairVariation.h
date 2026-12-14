#ifndef EEC_RUN3_PAIR_VARIATION_H
#define EEC_RUN3_PAIR_VARIATION_H
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
namespace EECRun3Pair {
// c = inverse efficiency. error is an ABSOLUTE efficiency uncertainty, not an
// inverse-correction error. The two returned entries preserve the existing
// Plus (efficiency up / weight down), Minus (efficiency down / weight up) names.
inline std::pair<double,double> Vary(double c, double efficiencyError, double trackAmplitude) {
  if(!std::isfinite(c) || c<=0 || !std::isfinite(efficiencyError) || efficiencyError<0 ||
     !std::isfinite(trackAmplitude) || trackAmplitude<0 || trackAmplitude>=1)
    throw std::invalid_argument("Invalid pair-variation inputs or efficiency-error units");
  const double efficiency=1/c;
  const double delta=std::max(2*trackAmplitude*std::abs(1-efficiency),efficiencyError);
  if(!std::isfinite(efficiency+delta) || efficiency-delta<=0)
    throw std::domain_error("Unsupported pair variation: nonpositive efficiency denominator; no clipping permitted");
  return {1/(efficiency+delta),1/(efficiency-delta)};
}
}
#endif
