// NA6PCCopyright
#ifndef NA6P_MUON_GSF_MATCHING_H
#define NA6P_MUON_GSF_MATCHING_H

#include "NA6PRecoParam.h"
#include "Propagator.h"
#include <array>

namespace na6p::gsf
{
constexpr int MaxBranches = 4;

inline bool useMatching(const NA6PRecoParam& cfg)
{
  return cfg.mtUseGSF && cfg.mtGSFMatching && (cfg.mtGSFPlugMode || cfg.mtGSFNComponents > 1);
}

// Ephemeral prediction for one MS track. No mixture is stored in the ROOT tree.
struct Prediction {
  struct Branch {
    NA6PTrackParCov state;
    double logPrior;
  };
  std::array<Branch, MaxBranches> branches;
  bool geometry = false;
  int size = 0;
  double logPeak = 0.;

  Prediction(const NA6PTrackParCov& ms, Propagator::PropOpt opt, const NA6PRecoParam& cfg);
  float score(const NA6PTrackParCov& vt) const;
};
} // namespace na6p::gsf
#endif
