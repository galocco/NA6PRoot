// NA6PCCopyright

#include "NA6PFastTrackFitter.h"
#include "MuonPlugGSF.h"
#include <limits>
#include <algorithm>
#include <array>
#include <cmath>

namespace
{
using State = NA6PTrackParCov;
struct Hypothesis {
  double prior;
  State::LossComponent loss;
};

// test/calibrateMuonGSF.py, nominal absorber loss in GeV. Rows are indexed
// by MS-side momentum below/above 5 GeV/c. The broad term includes path errors.
constexpr Hypothesis two[2][2] = {
  {{0.70313125, {0.95683422, 0.07242405}}, {0.29686875, {1.00751424, 0.41200208}}},
  {{0.74628653, {0.92010740, 0.12310102}}, {0.25371347, {1.14755766, 0.60534632}}}};
constexpr Hypothesis three[2][3] = {
  {{0.57243676, {0.93903551, 0.05681469}}, {0.20635800, {1.05930631, 0.09439699}}, {0.22120524, {0.98172500, 0.46710569}}},
  {{0.58931840, {0.89252523, 0.09227667}}, {0.24069997, {1.07473016, 0.16263343}}, {0.16998163, {1.14119926, 0.73300030}}}};

struct Component {
  State state;
  NA6PTrackPar reference;
  double logWeight = 0.;
  double weight = 1.;
  std::array<float, NA6PTrack::kMaxLr> chi2{};
};
using Mixture = std::array<Component, na6p::gsf::MaxBranches>;

bool valid(State& state)
{
  for (auto v : state.getParam()) {
    if (!std::isfinite(v)) {
      return false;
    }
  }
  for (auto v : state.getCov()) {
    if (!std::isfinite(v)) {
      return false;
    }
  }
  return std::abs(state.getTx()) < 1.f && state.getQ2Pxz() != 0.f && state.hasPositiveCovariance();
}

bool update(Component& c, const NA6PBaseCluster& hit, int index, float limit)
{
  auto& t = c.state;
  const double xx = double(t.getSigmaX2()) + hit.getSigXX();
  const double xy = double(t.getSigmaYX()) + hit.getSigYX();
  const double yy = double(t.getSigmaY2()) + hit.getSigYY();
  const double det = xx * yy - xy * xy;
  const float chi = t.getPredictedChi2(hit);
  if (!(xx > 0. && det > 0.) || !std::isfinite(det) || !std::isfinite(chi) || chi < 0.f ||
      (limit > 0.f && chi > limit) || !t.update(hit) || !valid(t)) {
    return false;
  }
  c.chi2[index] = chi;
  c.logWeight -= .5 * (chi + std::log(det));
  return true;
}

void normalize(Mixture& components, int& n, double threshold)
{
  double peak = components[0].logWeight;
  for (int i = 1; i < n; ++i) {
    peak = std::max(peak, components[i].logWeight);
  }
  double total = 0.;
  for (int i = 0; i < n; ++i) {
    auto& c = components[i];
    c.weight = std::exp(c.logWeight - peak);
    total += c.weight;
  }
  int kept = 0;
  double sum = 0.;
  for (int i = 0; i < n; ++i) {
    const auto& c = components[i];
    if (c.weight > 0. && c.weight >= threshold * total) {
      sum += c.weight;
      if (kept != i) {
        components[kept] = c;
      }
      ++kept;
    }
  }
  n = kept;
  for (int i = 0; i < n; ++i) {
    components[i].weight /= sum;
    components[i].logWeight = std::log(components[i].weight);
  }
}

State collapse(const Mixture& components, int n)
{
  State out = components[0].state;
  if (n == 1) {
    return out;
  }
  double mean[5]{};
  for (int k = 0; k < n; ++k) {
    const auto& c = components[k];
    for (int i = 0; i < 5; ++i) {
      mean[i] += c.weight * c.state.getParam(i);
    }
  }
  for (int i = 0; i < 5; ++i) {
    out.setParam(i, mean[i]);
    for (int j = 0; j <= i; ++j) {
      double value = 0.;
      for (int k = 0; k < n; ++k) {
        const auto& c = components[k];
        const double di = c.state.getParam(i) - mean[i];
        const double dj = c.state.getParam(j) - mean[j];
        value += c.weight * (c.state.getCovMatElem(i, j) + di * dj);
      }
      out.setCovMatElem(i, j, value);
    }
  }
  return out;
}
} // namespace

namespace na6p::gsf
{
namespace
{
// Cholesky gives both the whitened residual and the log normalization.
// Omitting VT evaluates the MS density at its own mean.
double logDensity(const State& ms, const State* vt, double* peak = nullptr)
{
  double lower[5][5], residual[5];
  double value = 0., norm = 0.;
  for (int i = 0; i < 5; ++i) {
    double d = vt ? double(ms.getParam(i)) - vt->getParam(i) : 0.;
    for (int j = 0; j <= i; ++j) {
      double a = ms.getCovMatElem(i, j) + (vt ? vt->getCovMatElem(i, j) : 0.);
      for (int k = 0; k < j; ++k) {
        a -= lower[i][k] * lower[j][k];
      }
      if (j < i) {
        lower[i][j] = a / lower[j][j];
        d -= lower[i][j] * residual[j];
      } else {
        if (!(a > 0.)) {
          return -std::numeric_limits<double>::infinity();
        }
        lower[i][i] = std::sqrt(a);
        residual[i] = d / lower[i][i];
        norm -= .5 * std::log(a);
        value -= .5 * residual[i] * residual[i];
      }
    }
  }
  if (peak) {
    *peak = norm;
  }
  return value + norm;
}

double logAdd(double a, double b)
{
  return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b)));
}
} // namespace

Prediction::Prediction(const State& ms, Propagator::PropOpt opt, const NA6PRecoParam& cfg)
{
  if (cfg.mtGSFPlugMode) {
    geometry = true;
    auto paths = throughPlug(ms, cfg.mtZMatching, opt, cfg);
    for (int i = 0; i < paths.size; ++i) {
      auto& p = paths.data[i];
      if (valid(p.state)) {
        branches[size++] = {p.state, std::log(p.weight)};
      }
    }
    return;
  }
  const int count = cfg.mtGSFNComponents;
  const bool high = ms.getP() >= 5.f;
  const auto* model = count == 2 ? two[high] : three[high];
  opt.linRef = nullptr;
  for (int i = 0; i < count; ++i) {
    auto& branch = branches[size];
    branch.state = ms;
    branch.state.setPID(PID::Muon);
    if (!Propagator::Instance()->propagateToZ(branch.state, cfg.mtZMatching, opt, &model[i].loss) ||
        !valid(branch.state)) {
      continue;
    }
    branch.logPrior = std::log(model[i].prior);
    const double peak = branch.logPrior + logDensity(branch.state, nullptr);
    logPeak = size ? logAdd(logPeak, peak) : peak;
    ++size;
  }
}

float Prediction::score(const State& vt) const
{
  if (geometry && size == 1) {
    return branches[0].state.getPredictedChi2(vt);
  }
  double logSum = -std::numeric_limits<double>::infinity();
  double reference = geometry ? logSum : logPeak;
  for (int i = 0; i < size; ++i) {
    const auto& b = branches[i];
    double peak = 0.;
    const double term = b.logPrior + logDensity(b.state, &vt, &peak);
    if (std::isfinite(term)) {
      logSum = logAdd(logSum, term);
      if (geometry) {
        reference = logAdd(reference, b.logPrior + peak);
      }
    }
  }
  // Geometry mode uses the zero-residual combined density so that identical
  // branches give exactly the KF score. Energy-loss mode keeps its MS peak.
  return std::isfinite(logSum) ? 2. * (reference - logSum) : std::numeric_limits<float>::infinity();
}
} // namespace na6p::gsf

float NA6PFastTrackFitter::fitMuonGSF(State& seed, int dir, bool useLinRef, int firstMS, int count, float minWeight,
                                     const NA6PRecoParam* plug)
{
  if (plug) {
    if (dir != -1 || useLinRef) {
      return -1.f;
    }
    count = plug->mtGSFPlugMaxComponents;
    minWeight = plug->mtGSFPlugMinWeight;
  }
  mChi2Buffer.clear();
  if (mNClusters < 2 || mNClusters > NA6PTrack::kMaxLr || count < 1 || count > (plug ? na6p::gsf::MaxBranches : 3) ||
      !(minWeight >= 0.f && minWeight < 1.f / count) || (dir != -1 && dir != 1)) {
    return -1.f;
  }
  if (count == 1 || mPropOpt.matCorr == Propagator::MatCorrType::USEMatCorrNONE) {
    return fitSeed(seed, true, dir, useLinRef);
  }
  const int start = dir > 0 ? mMinLayerWithCl : mMaxLayerWithCl;
  const int stop = (dir > 0 ? mMaxLayerWithCl : mMinLayerWithCl) + dir;
  Mixture components{};
  auto& initial = components[0];
  initial.state = seed;
  initial.state.setXYZ(getCluster(start)->getXYZ());
  initial.state.resetCovariance(State::MaxErrSelRescale);
  initial.reference = initial.state;
  int n = 1, hits = 0;
  bool previousMS = start >= firstMS;
  auto* prop = Propagator::Instance();
  auto opt = mPropOpt;
  for (int layer = start; layer != stop; layer += dir) {
    const auto* hit = getCluster(layer);
    if (!hit) {
      continue;
    }
    const Hypothesis* model = nullptr;
    const bool crossing = (layer >= firstMS) != previousMS;
    if (crossing && plug) {
      previousMS = false;
      auto paths = na6p::gsf::throughPlug(components[0].state, hit->getZ(), opt, *plug);
      n = paths.size;
      for (int i = n - 1; i >= 0; --i) {
        components[i] = components[0];
        components[i].state = paths.data[i].state;
        components[i].logWeight = std::log(paths.data[i].weight);
      }
    } else if (crossing) {
      previousMS = !previousMS;
      // Approximate the rear momentum on the outward pass with the median
      // loss near the bin edge. Never consult MC or subsequent measurements.
      const bool high = components[0].state.getP() >= (dir > 0 ? 6.35f : 5.f);
      model = count == 2 ? two[high] : three[high];
      n = count;
      for (int i = n - 1; i >= 0; --i) {
        components[i] = components[0];
        components[i].logWeight = std::log(model[i].prior);
      }
    }
    int survivors = 0;
    for (int i = 0; i < n; ++i) {
      auto& c = components[i];
      opt.linRef = useLinRef ? &c.reference : nullptr;
      if (prop->propagateToZ(c.state, hit->getZ(), opt, model ? &model[i].loss : nullptr) &&
          update(c, *hit, hits, mMaxChi2Cl)) {
        if (survivors != i) {
          components[survivors] = c;
        }
        ++survivors;
      }
    }
    if (!survivors) {
      return -1.f;
    }
    n = survivors;
    normalize(components, n, minWeight);
    if (!n) {
      return -1.f;
    }
    ++hits;
  }

  auto result = collapse(components, n);
  opt.linRef = nullptr;
  if ((dir < 0 && mPropagateToPrimVert && mIsPrimVertSet && !prop->propagateToZ(result, mPrimVertZ, opt)) || !valid(result)) {
    return -1.f;
  }
  seed = result;
  float total = 0.f;
  for (int i = 0; i < hits; ++i) {
    double chi = 0.;
    for (int k = 0; k < n; ++k) {
      chi += components[k].weight * components[k].chi2[i];
    }
    mChi2Buffer.push_back(chi);
    total += mChi2Buffer.back();
  }
  return total;
}
