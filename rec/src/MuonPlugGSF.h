// NA6PCCopyright
#pragma once

#include "MuonGSFMatching.h"

namespace na6p::gsf
{
struct Path {
  NA6PTrackParCov state;
  double weight = 1.;
  double loss = 0.; // accumulated energy restored inward, GeV
  double lossVariance = 0.;
};

struct Paths {
  std::array<Path, MaxBranches> data;
  int size = 0;
};

// Condition on the tangent plane of the cylinder at the projected position.
// The two conditional moments are expressed at the original state Z.
bool splitRadial(const Path& parent, double dz, double radius, double window, double minWeight,
                 Path& inside, Path& outside);
Path merge(const Path& a, const Path& b);
Paths throughPlug(const NA6PTrackParCov& start, float target, Propagator::PropOpt opt, const NA6PRecoParam& cfg);
} // namespace na6p::gsf
