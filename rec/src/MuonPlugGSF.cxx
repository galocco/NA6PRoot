// NA6PCCopyright
#include "MuonPlugGSF.h"
#include "NA6PLayoutParam.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace na6p::gsf
{
namespace
{
using State = NA6PTrackParCov;

bool physical(const State& t)
{
  return std::abs(t.getTx()) < 1.f && std::isfinite(t.getTy()) &&
         std::isfinite(t.getQ2Pxz()) && t.getQ2Pxz() != 0.f;
}

// Gradient of radius after a short straight extrapolation to a slice centre.
// The actual propagation through the slice uses the full field and TGeo.
double radialProjection(const State& t, double dz, double& r, double* v)
{
  const double inv = 1. / t.getCosPsi(), tx = t.getTx(), ty = t.getTy();
  const double x = t.getX() + dz * tx * inv;
  const double y = t.getY() + dz * ty * inv;
  r = std::hypot(x, y);
  if (!(r > 1.e-8)) {
    return 0.;
  }
  const double h[4] = {x / r, y / r, dz * (x + y * tx * ty) * inv * inv * inv / r, dz * y * inv / r};
  double variance = 0.;
  for (int i = 0; i < 5; ++i) {
    v[i] = 0.;
    for (int j = 0; j < 4; ++j) {
      v[i] += t.getCovMatElem(i, j) * h[j];
    }
    if (i < 4) {
      variance += v[i] * h[i];
    }
  }
  return std::sqrt(std::max(0., variance));
}

using Buffer = std::array<Path, 2 * MaxBranches>;

// Merge the pair with the smallest weighted separation in diagonal units.
// Only the choice of pair uses the diagonal approximation.
void reduce(Buffer& paths, int& n, int limit)
{
  while (n > limit) {
    int a = 0, b = 1;
    double best = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        const auto& u = paths[i];
        const auto& v = paths[j];
        double d2 = 0.;
        for (int k = 0; k < 5; ++k) {
          const double d = double(u.state.getParam(k)) - v.state.getParam(k);
          const double variance = u.state.getCovMatElem(k, k) + v.state.getCovMatElem(k, k);
          d2 += d * d / std::max(variance, 1.e-20);
        }
        d2 *= u.weight * v.weight / (u.weight + v.weight);
        if (d2 < best) {
          best = d2;
          a = i;
          b = j;
        }
      }
    }
    paths[a] = merge(paths[a], paths[b]);
    paths[b] = paths[--n];
  }
}

bool advance(Path& p, float z, const Propagator::PropOpt& opt)
{
  const double energy = p.state.getEnergy();
  if (!Propagator::Instance()->propagateToZ(p.state, z, opt) || !physical(p.state)) {
    return false;
  }
  p.loss += p.state.getEnergy() - energy;
  return true;
}
} // namespace

bool splitRadial(const Path& parent, double dz, double radius, double window, double minWeight,
                 Path& inside, Path& outside)
{
  const auto& t = parent.state;
  double r, v[5];
  const double sigma = radialProjection(t, dz, r, v);
  if (!(sigma > 0.) || std::abs(r - radius) > window * sigma) {
    return false;
  }
  const double d = (r - radius) / sigma;
  const double pin = .5 * std::erfc(d / std::sqrt(2.));
  const double pout = .5 * std::erfc(-d / std::sqrt(2.));
  if (parent.weight * std::min(pin, pout) < std::max(minWeight, 1.e-12)) {
    return false; // keep the entire parent, including its covariance
  }
  const double density = .3989422804014327 * std::exp(-.5 * d * d);
  for (auto& x : v) {
    x /= sigma;
  }
  auto condition = [&](Path& child, double probability, double shift) {
    child = parent;
    child.weight *= probability;
    const double reduction = shift * (shift + d);
    for (int i = 0; i < 5; ++i) {
      child.state.setParam(i, t.getParam(i) + shift * v[i]);
      for (int j = 0; j <= i; ++j) {
        child.state.setCovMatElem(i, j, t.getCovMatElem(i, j) - reduction * v[i] * v[j]);
      }
    }
    return physical(child.state) && child.state.getQ2Pxz() * t.getQ2Pxz() > 0.f &&
           child.state.hasPositiveCovariance();
  };
  return condition(inside, pin, -density / pin) && condition(outside, pout, density / pout);
}

Path merge(const Path& a, const Path& b)
{
  Path result = a;
  result.weight += b.weight;
  const double w = b.weight / result.weight;
  const double delta = b.loss - a.loss;
  result.loss += w * delta;
  result.lossVariance = (1. - w) * a.lossVariance + w * b.lossVariance + w * (1. - w) * delta * delta;
  double diff[5];
  for (int i = 0; i < 5; ++i) {
    diff[i] = double(b.state.getParam(i)) - a.state.getParam(i);
    result.state.setParam(i, a.state.getParam(i) + w * diff[i]);
    for (int j = 0; j <= i; ++j) {
      result.state.setCovMatElem(i, j, (1. - w) * a.state.getCovMatElem(i, j) + w * b.state.getCovMatElem(i, j) +
                                       w * (1. - w) * diff[i] * diff[j]);
    }
  }
  return result;
}

Paths throughPlug(const State& start, float target, Propagator::PropOpt opt, const NA6PRecoParam& cfg)
{
  const auto& layout = NA6PLayoutParam::Instance();
  const int slices = layout.nAbsorberSlices - layout.nAbsorberSlicesWall;
  if (!start.isValid() || !physical(start) || !(opt.maxStep > 0.f) || target > start.getZ() ||
      slices < 0 || slices > NA6PLayoutParam::MaxAbsorberSlices) {
    return {};
  }
  opt.linRef = nullptr;
  Paths current;
  current.data[0].state = start;
  current.size = 1;
  double rear = layout.posZStartAbsorber;
  for (int i = 0; i < slices; ++i) {
    rear += layout.thicknessAbsorber[i];
  }
  Buffer next;
  bool branched = false;
  const int limit = std::clamp(cfg.mtGSFPlugMaxComponents, 2, MaxBranches);
  const bool useMaterial = opt.matCorr != Propagator::MatCorrType::USEMatCorrNONE;
  for (int i = slices - 1; useMaterial && i >= 0 && rear > target; --i) {
    const double front = rear - layout.thicknessAbsorber[i];
    const double top = std::min(rear, double(start.getZ()));
    rear = front;
    if (front >= top || layout.radPlug[i] <= 0.f || layout.medAbsorberPlug[i].empty()) {
      continue;
    }
    const float entry = top, exit = std::max(front, double(target));
    const double dz = .5 * (exit - entry);
    int n = 0;
    for (int j = 0; j < current.size; ++j) {
      auto& parent = current.data[j];
      if (!advance(parent, entry, opt)) {
        continue;
      }
      int children = 1;
      // Try the inner hole as well for an annular plug. Never duplicate a
      // parent's probability when two boundaries overlap its error envelope.
      for (double radius : {layout.radPlug[i], layout.radPlugInt[i]}) {
        if (radius > 0. && splitRadial(parent, dz, radius, cfg.mtGSFPlugNSigma,
                                       cfg.mtGSFPlugMinWeight, next[n], next[n + 1])) {
          children = 2;
          branched = true;
          break;
        }
      }
      if (children == 1) {
        next[n] = parent;
      }
      const int first = n;
      for (int k = first; k < first + children; ++k) {
        if (advance(next[k], exit, opt)) {
          if (n != k) {
            next[n] = next[k];
          }
          ++n;
        }
      }
    }
    if (!n) {
      return {};
    }
    reduce(next, n, limit);
    current.size = n;
    for (int j = 0; j < n; ++j) {
      current.data[j] = next[j];
    }
  }
  double total = 0.;
  int n = 0;
  for (int j = 0; j < current.size; ++j) {
    auto& p = current.data[j];
    if (advance(p, target, opt) && p.state.hasPositiveCovariance()) {
      total += p.weight;
      if (n != j) {
        current.data[n] = p;
      }
      ++n;
    }
  }
  current.size = n;
  for (int j = 0; j < n; ++j) {
    current.data[j].weight /= total;
  }
  if (n && cfg.mtGSFPlugMode >= 2 && branched) {
    auto& p = current.data[0];
    for (int j = 1; j < n; ++j) {
      p = merge(p, current.data[j]);
    }
    current.size = 1;
    if (cfg.mtGSFPlugMode == 3) {
      // Control: keep the nominal KF mean and only add path-loss variance.
      p.state = start;
      if (!Propagator::Instance()->propagateToZ(p.state, target, opt)) {
        return {};
      }
      const double momentum = p.state.getP();
      const double du = p.state.getQ2Pxz() * p.state.getEnergy() / (momentum * momentum);
      p.state.incCovMatElem(4, 4, du * du * p.lossVariance);
    }
  }
  return current;
}
} // namespace na6p::gsf
