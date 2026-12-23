// NA6PCCopyright

#include <fmt/format.h>
#include <fairlogger/Logger.h>
#include <TGeoManager.h>
#include <TFile.h>
#include <TSystem.h>
#include "NA6PVertex.h"
#include "MagneticField.h"
#include "NA6PPhysConst.h"
#include "NA6PFastTrackFitter.h"
#include "NA6PLayoutParam.h"
#include "NA6PRecoParam.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include "NA6PVerTelCluster.h"
#include "NA6PMuonSpecCluster.h"
#include "NA6PLine.h"
#include "Seeder.h"

NA6PFastTrackFitter::NA6PFastTrackFitter()
{
  if (TGeoGlobalMagField::Instance()->GetField() == nullptr) {
    Propagator::loadField();
  }
}

void NA6PFastTrackFitter::printClusters() const
{
  for (int jLay = 0; jLay < getNLayers(); ++jLay) {
    if (mClusters[jLay])
      LOGP(info, "Layer {} Cluster position = {} {} {}", jLay, mClusters[jLay]->getX(), mClusters[jLay]->getY(), mClusters[jLay]->getZ());
    else
      LOGP(info, "Layer {} No cluster", jLay);
  }
}

void NA6PFastTrackFitter::setSeed(const float* pos, const float* mom, int charge) // RSTODO
{
  if (!pos || !mom) {
    LOGP(error, "Null pointers passer seed");
    return;
  }
  mSeed.initParam(pos, mom, charge);
}

bool NA6PFastTrackFitter::constrainTrackToVertex(NA6PTrack& trc, const NA6PVertex& pv)
{
  NA6PTrackParCov t = trc;
  if (!Propagator::Instance()->propagateToZ(t, pv.getZ(), mPropOpt)) {
    return false;
  }
  // create a pseudocluster for the vertex, use -1 for layer to distinguish it from detector hits
  NA6PBaseCluster vClu(pv.getX(), pv.getY(), pv.getZ(), 1, -1);
  auto [tx, ty] = t.getSlopesXY(); // project covariance matrix elements using track direction
  auto sxx = pv.getSigmaX2() + (tx * tx * pv.getSigmaZ2()) - (2.0f * tx * pv.getSigmaXZ());
  auto syy = pv.getSigmaY2() + (ty * ty * pv.getSigmaZ2()) - (2.0f * ty * pv.getSigmaYZ());
  auto sxy = pv.getSigmaXY() + (tx * ty * pv.getSigmaZ2()) - (tx * pv.getSigmaYZ()) - (ty * pv.getSigmaXZ());
  vClu.setErr(sxx, sxy, syy);
  auto chi2 = t.getPredictedChi2(vClu);
  mChi2Buffer.push_back(chi2);
  if ((mMaxChi2VertConstr > 0.f && chi2 > mMaxChi2VertConstr) || !t.update(vClu)) {
    trc.getVertexConstrainedParam().invalidate();
    return false;
  }
  trc.setVertexConstrainedParam(t);
  return true;
}

int NA6PFastTrackFitter::getLayersForSeed(int dir, std::array<int, 3>& layForSeed)
{
  // define layers to be used in seed calculation depending on the options, in the order of track fit direction (dir>0 : forward)
  int nLayWithClus = countLayerWithClusters();
  if (nLayWithClus < 2) {
    LOGP(error, "Only {} layers with clusters, at least 2 needed for seeding", nLayWithClus);
    return 0;
  }
  layForSeed[2] = -1; // in case only 2 layers available
  if (nLayWithClus <= 3) {
    for (int i = 0; i < mNClusters; i++) {
      layForSeed[i] = mLayersWithClusters[i];
    }
    if (dir < 0) {
      std::swap(layForSeed[0], layForSeed[nLayWithClus - 1]);
    }
    return nLayWithClus;
  }
  // select layers for seed determination
  if (mSeedOption == kEdgeClusters) {
    if (dir > 0) {
      for (int i = 0; i < 3 && i < nLayWithClus; ++i) {
        layForSeed[i] = mLayersWithClusters[i];
      }
    } else {
      for (int i = 0; i < 3 && i < nLayWithClus; ++i) {
        layForSeed[i] = mLayersWithClusters[nLayWithClus - 1 - i];
      }
    }
  } else { // max lever arm
    layForSeed[0] = mLayersWithClusters[0];
    layForSeed[2] = mLayersWithClusters[nLayWithClus - 1];
    int mid = (layForSeed[0] + layForSeed[2]) / 2, best = -1, bestDist = 999; // Find closest layer to midpoint
    for (int i = 1; i < nLayWithClus - 1; ++i) {
      int dist = std::abs(mLayersWithClusters[i] - mid);
      if (dist < bestDist) {
        bestDist = dist;
        best = mLayersWithClusters[i];
      }
    }
    layForSeed[1] = best;
    if (dir < 0) {
      std::swap(layForSeed[0], layForSeed[2]);
    }
  }
  return 3;
}

bool NA6PFastTrackFitter::computeSeed(int dir, std::array<int, 3>& layForSeed, NA6PTrackPar* seed)
{
  // layers are provided in increasing order if dir>0 (forward fit) and decreasing if dir<0 (backward fit), seed is defined at 1st provided cluster position
  if (!seed) {
    seed = &mSeed;
  }
  int nSeedLayers = layForSeed[2] >= 0 ? 3 : 2;
  const auto &xyz0 = mClusters[layForSeed[0]]->getXYZ(), xyz1 = mClusters[layForSeed[1]]->getXYZ();
  if (nSeedLayers == 2) {                              // straight line seed only
    const auto dpos01 = NA6PLine::getDiff(xyz0, xyz1); // c1 - c0
    seed->setXYZ(xyz0);
    auto pxzI = (dir > 0 ? 1.f : -1.f) / std::hypot(dpos01[0], dpos01[2]);
    seed->setTx(dpos01[0] * pxzI);
    seed->setTy(dpos01[1] * pxzI);
    seed->setQ2Pxz(1.f / mMostProbableP);
    return true;
  }
  const auto& xyz2 = mClusters[layForSeed[2]]->getXYZ();

#ifdef _LOG_MC_TRUTH_MODE_
  auto mcLab = getMCTruthStatus(); // RSREM
  LOGP(info, "seed Dir{} L:{}/{}/{} MCComposedLabel:{}", dir, layForSeed[0], layForSeed[1], layForSeed[2], mcLab.asString());
#endif //_LOG_MC_TRUTH_MODE_
  return Seeder::create(*seed, dir > 0, xyz0, xyz1, xyz2, mSeedImprovePrec, mPID);
}

bool NA6PFastTrackFitter::computeSeed(int dir, NA6PTrackPar* seed)
{
  // compute track seed from 3 (or 2) clusters
  // dir = 1 -> forward dir = -1 -> backward
  if (!seed) {
    seed = &mSeed;
  }
  std::array<int, 3> layForSeed = {-1, -1, -1};
  int nSeedLayers = getLayersForSeed(dir, layForSeed);
  if (nSeedLayers < 2) {
    seed->invalidate();
    LOGP(error, "Cannot compute seed with {} seeding layers", nSeedLayers);
    return false;
  }
  return computeSeed(dir, layForSeed, seed);
}

void NA6PFastTrackFitter::printSeed() const
{
  if (mSeed.isValid()) {
    LOGP(info, "Seed for tracking: {}", mSeed.asString());
  } else
    LOGP(info, "Seed not set");
}

float NA6PFastTrackFitter::fitSeed(NA6PTrackParCov& seed, bool resetCovMat, int dir, bool useLinRef)
{
  // fit track (already seeded but not necessarily at the position of the 1st cluster to fit.
  // If the covariance matrix reset it requested, then the track position is imposed at the 1st cluster to fit (w/o propagating other track params)
  // and the covariance is reset. Otherwise (assuming that the fit is a continuation of the existing fit), the track is propagated to the 1st point
  // (including the cov. matrix propagation).
  // If useLinRef is true, the clone of the seed is used for the KF linearization, otherwise the linearization is done wrt the track being updated.
  // The propagation is done with the PID of the provided seed (or that of linRef, if provided).
  //
  // In case of the sucessful fit return total chi2, otherwise negative number
  if (mNClusters < 2) {
    LOGP(error, "Cannot fit track with only {} clusters\n", mNClusters);
    return -1.f;
  }
  float chi2Tot = 0.f;
  mChi2Buffer.clear();
  auto prop = Propagator::Instance();
  int step = 1, startL = mMinLayerWithCl, stopL = mMaxLayerWithCl + step;
  if (dir < 0) {
    startL = mMaxLayerWithCl;
    step = -1;
    stopL = mMinLayerWithCl - 1;
  }
  if (resetCovMat) {
    auto cl = getCluster(startL);
    seed.setXYZ(cl->getXYZ());
    seed.resetCovariance(NA6PTrackParCov::MaxErrSelRescale);
  }
  NA6PTrackPar linRefLoc(seed);
  mPropOpt.linRef = useLinRef ? &linRefLoc : nullptr;

#ifdef _LOG_MC_TRUTH_MODE_
  auto mcLab = getMCTruthStatus(); // RSREM
#endif                             //_LOG_MC_TRUTH_MODE_

  int cntCl = 0;
  for (int il = startL; il != stopL; il += step) {
    if (!mClusters[il]) {
      continue;
    }
    const auto& cl = *mClusters[il];
    float chi2 = 0;
    if (!prop->propagateToZ(seed, cl.getZ(), mPropOpt)) {
#ifdef _LOG_MC_TRUTH_MODE_
      LOGP(info, "DBG fitSeed fail: propagate il={} z={} MCComposedLabel={} state={}", il, cl.getZ(), mcLab.asString(), seed.asString());
#endif //_LOG_MC_TRUTH_MODE_
      chi2Tot = -1;
      break;
    }
#ifdef _LOG_MC_TRUTH_MODE_
    if (mcLab.isSet()) {
      LOGP(info, "DBGR Before update {}/{}: {}", cntCl, mNClusters, seed.asString());
    }
#endif //_LOG_MC_TRUTH_MODE_
    chi2 = seed.getPredictedChi2(cl);
    mChi2Buffer.push_back(chi2);
#ifdef _LOG_MC_TRUTH_MODE_
    if (mcLab.isSet()) {
      LOGP(info, "DBGR chi2={} for cluster {}", chi2, cl.asString());
    }
#endif //_LOG_MC_TRUTH_MODE_
    if (mMaxChi2Cl > 0.f && chi2 > mMaxChi2Cl) {
#ifdef _LOG_MC_TRUTH_MODE_
      const auto dx = seed.getX() - cl.getX();
      const auto dy = seed.getY() - cl.getY();
      const auto exx = seed.getSigmaX2() + cl.getSigXX();
      const auto eyx = seed.getSigmaYX() + cl.getSigYX();
      const auto eyy = seed.getSigmaY2() + cl.getSigYY();
      const auto det = exx * eyy - eyx * eyx;
      LOGP(info, "DBG fitSeed fail chi2 at {}/{} il={} chi2={:.3f} max={} TrackMCLabel={} cluLabs={} clXYZ=({:.3e},{:.3e},{:.3e}) state={}", cntCl, mNClusters,
           il, chi2, mMaxChi2Cl, mcLab.asString(), clusterLabelsAsString(cl), cl.getX(), cl.getY(), cl.getZ(), seed.asString());
      LOGP(info, "DBG predChi2 new: frame=labXY il={} TrackMCLabel={} cluLabs={} dx={} dy={} trXY=({},{}) clXY=({},{}) trCov=({:.3e},{:.3e},{:.3e}) clCov=({:.3e},{:.3e},{:.3e}) sumcov=({:.3e},{:.3e},{:.3e}) det={} chi2={}",
           il, mcLab.asString(), clusterLabelsAsString(cl), dx, dy, seed.getX(), seed.getY(), cl.getX(), cl.getY(), seed.getSigmaX2(), seed.getSigmaYX(), seed.getSigmaY2(),
           cl.getSigXX(), cl.getSigYX(), cl.getSigYY(), exx, eyx, eyy, det, chi2);
#endif //_LOG_MC_TRUTH_MODE_
      chi2Tot = -1;
      break;
    } else if (!seed.update(cl)) {
#ifdef _LOG_MC_TRUTH_MODE_
      LOGP(info, "DBG fitSeed fail: update il={} chi2={:.3f} TrackMCLabel={} cluLabs={} clXYZ=({:.3e},{:.3e},{:.3e}) state={}",
           il, chi2, mcLab.asString(), clusterLabelsAsString(cl), cl.getX(), cl.getY(), cl.getZ(), seed.asString());
#endif //_LOG_MC_TRUTH_MODE_
      chi2Tot = -1;
      break;
#ifdef _LOG_MC_TRUTH_MODE_
    } else if (mcLab.isSet()) {
      LOGP(info, "DBG fitSeed OK chi2 at {}/{} il={} chi2={:.3f}/{:.3f} max={} TrackMCLabel={} cluLabs={} clXYZ=({:.3e},{:.3e},{:.3e}) state={}", cntCl, mNClusters,
           il, chi2, chi2 + chi2Tot, mMaxChi2Cl, mcLab.asString(), clusterLabelsAsString(cl), cl.getX(), cl.getY(), cl.getZ(), seed.asString());
#endif //_LOG_MC_TRUTH_MODE_
    }
#ifdef _LOG_MC_TRUTH_MODE_
    if (mcLab.isSet()) {
      LOGP(debug, "DBGR After update {}/{}: {}", cntCl, mNClusters, seed.asString());
    }
#endif //_LOG_MC_TRUTH_MODE_
    chi2Tot += chi2;
    cntCl++;
  }

  if (dir < 0 && mPropagateToPrimVert && mIsPrimVertSet && !prop->propagateToZ(seed, mPrimVertZ, mPropOpt)) {
    return -1.f;
  }

  mPropOpt.linRef = nullptr;
  return chi2Tot;
}

void NA6PFastTrackFitter::addClustersToTrack(NA6PTrack& tr)
{
  for (int i = mMinLayerWithCl; i <= mMaxLayerWithCl; i++) {
    const auto* cl = getCluster(i);
    if (cl) {
      tr.addCluster(cl);
    }
  }
}

NA6PMCComposedLabel NA6PFastTrackFitter::getMCTruthStatus()
{
  NA6PMCComposedLabel lbl;
  if (!mCluMCLabels) {
    return lbl;
  }
  std::vector<std::pair<NA6PMCComposedLabel, int>> occurrences;
  for (int jl = mMinLayerWithCl; jl <= mMaxLayerWithCl; ++jl) {
    if (!mClusters[jl]) {
      continue;
    }
    const int cluID = mClusters[jl]->getClusterIndex();
    std::span labels = mCluMCLabels->getLabels(cluID);
    for (const auto currLbl : labels) {
      bool found{false};
      for (auto& occ : occurrences) {
        if (currLbl == occ.first) {
          occ.second++;
          found = true;
          break;
        }
      }
      if (!found) {
        occurrences.emplace_back(currLbl, 1);
      }
    }
  }
  if (occurrences.empty()) {
    return lbl;
  }
  auto occIter = occurrences.begin();
  auto occWin = occIter;
  while (++occIter != occurrences.end()) {
    if (occWin->second < occIter->second) {
      occWin = occIter;
    }
  }
  lbl = occWin->first;
  lbl.setFakeFlag(occWin->second < mNClusters);
  return lbl;
}

std::string NA6PFastTrackFitter::clusterLabelsAsString(const NA6PBaseCluster& cl) const
{
  std::string allLabels = "";
  if (mCluMCLabels) {
    const int cluID = cl.getClusterIndex();
    std::span labels = mCluMCLabels->getLabels(cluID);
    int nLabels = labels.size();
    for (int jLab = 0; jLab < nLabels; jLab++) {
      if (nLabels > 1)
        allLabels.append(fmt::format("({})", jLab));
      NA6PMCComposedLabel lbl = labels[jLab];
      allLabels.append(lbl.asString());
      if (nLabels > 1)
        allLabels.append(",");
    }
  }
  return allLabels;
}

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

using Buffer = std::array<GSFComponent, 2 * MaxBranches>;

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

bool advance(GSFComponent& p, float z, const Propagator::PropOpt& opt)
{
  return Propagator::Instance()->propagateToZ(p.state, z, opt) && physical(p.state);
}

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
} // namespace

bool splitRadial(const GSFComponent& parent, double dz, double radius, double window, double minWeight,
                 GSFComponent& inside, GSFComponent& outside)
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
  auto condition = [&](GSFComponent& child, double probability, double shift) {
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

GSFComponent merge(const GSFComponent& a, const GSFComponent& b)
{
  GSFComponent result = a;
  result.weight += b.weight;
  const double w = b.weight / result.weight;
  double diff[5];
  for (int i = 0; i < 5; ++i) {
    diff[i] = double(b.state.getParam(i)) - a.state.getParam(i);
    result.state.setParam(i, a.state.getParam(i) + w * diff[i]);
    for (int j = 0; j <= i; ++j) {
      result.state.setCovMatElem(i, j, (1. - w) * a.state.getCovMatElem(i, j) + w * b.state.getCovMatElem(i, j) + w * (1. - w) * diff[i] * diff[j]);
    }
  }
  return result;
}

} // namespace na6p::gsf

na6p::gsf::GSFMixture NA6PFastTrackFitter::propagateGSF(const NA6PTrackParCov& start, float target) const
{
  using namespace na6p::gsf;
  auto opt = mPropOpt;
  const auto& cfg = NA6PRecoParam::Instance();
  const auto& layout = NA6PLayoutParam::Instance();
  const int slices = layout.nAbsorberSlices - layout.nAbsorberSlicesWall;
  if (!start.isValid() || !physical(start) || !(opt.maxStep > 0.f) || target > start.getZ() ||
      slices < 0 || slices > NA6PLayoutParam::MaxAbsorberSlices) {
    return {};
  }
  opt.linRef = nullptr;
  GSFMixture current;
  current.data[0].state = start;
  current.size = 1;
  double rear = layout.posZStartAbsorber;
  for (int i = 0; i < slices; ++i) {
    rear += layout.thicknessAbsorber[i];
  }
  Buffer next;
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
    if (advance(p, target, opt) && valid(p.state)) {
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
  return current;
}

namespace
{
using State = NA6PTrackParCov;

// Cholesky gives both the whitened residual and the log normalization.
double logDensity(const State& ms, const State& vt, double& peak)
{
  double lower[5][5], residual[5];
  double value = 0., norm = 0.;
  for (int i = 0; i < 5; ++i) {
    double d = double(ms.getParam(i)) - vt.getParam(i);
    for (int j = 0; j <= i; ++j) {
      double a = ms.getCovMatElem(i, j) + vt.getCovMatElem(i, j);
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
  peak = norm;
  return value + norm;
}

double logAdd(double a, double b)
{
  return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b)));
}
} // namespace

float NA6PFastTrackFitter::getPredictedChi2GSF(const na6p::gsf::GSFMixture& mixture, const State& vt)
{
  if (mixture.size == 1) {
    return mixture.data[0].state.getPredictedChi2(vt);
  }
  double logSum = -std::numeric_limits<double>::infinity();
  double reference = logSum;
  for (int i = 0; i < mixture.size; ++i) {
    const auto& b = mixture.data[i];
    double peak = 0.;
    const double logPrior = std::log(b.weight);
    const double term = logPrior + logDensity(b.state, vt, peak);
    if (std::isfinite(term)) {
      logSum = logAdd(logSum, term);
      reference = logAdd(reference, logPrior + peak);
    }
  }
  // Normalize to zero residual so identical paths reproduce the KF chi2.
  return std::isfinite(logSum) ? 2. * (reference - logSum) : std::numeric_limits<float>::infinity();
}

namespace
{
struct Component {
  State state;
  double logWeight = 0.;
  double weight = 1.;
  std::array<float, NA6PTrack::kMaxLr> chi2{};
};
using Mixture = std::array<Component, na6p::gsf::MaxBranches>;

bool update(Component& c, const NA6PBaseCluster& hit, int index, float limit)
{
  auto& t = c.state;
  const double xx = double(t.getSigmaX2()) + hit.getSigXX();
  const double xy = double(t.getSigmaYX()) + hit.getSigYX();
  const double yy = double(t.getSigmaY2()) + hit.getSigYY();
  const double det = xx * yy - xy * xy;
  const float chi = t.getPredictedChi2(hit);
  if (!(xx > 0. && det > 0.) || !std::isfinite(det) || !std::isfinite(chi) || chi < 0.f ||
      (limit > 0.f && chi > limit) || !t.update(hit) || !na6p::gsf::valid(t)) {
    return false;
  }
  c.chi2[index] = chi;
  c.logWeight -= .5 * (chi + std::log(det));
  return true;
}

int normalize(Mixture& components, int n, double threshold)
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
  for (int i = 0; i < kept; ++i) {
    components[i].weight /= sum;
    components[i].logWeight = std::log(components[i].weight);
  }
  return kept;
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

float NA6PFastTrackFitter::fitSeedInwardGSF(State& seed, int firstLayerAfterAbsorber)
{
  const auto& cfg = NA6PRecoParam::Instance();
  const int count = cfg.mtGSFPlugMaxComponents;
  const float minWeight = cfg.mtGSFPlugMinWeight;
  mChi2Buffer.clear();
  // Require at least two hits and two possible branches, within the fixed chi2 and component buffers.
  // At least one normalized weight is >= 1/count, so it survives pruning.
  if (mNClusters < 2 || mNClusters > NA6PTrack::kMaxLr || count < 2 || count > na6p::gsf::MaxBranches ||
      !(minWeight >= 0.f && minWeight < 1.f / count)) {
    return -1.f;
  }
  // With material corrections disabled, all paths use the same transport model. Run the inward KF.
  if (mPropOpt.matCorr == Propagator::MatCorrType::USEMatCorrNONE) {
    return fitSeed(seed, true, -1, false);
  }
  // Fit the downstream hits with a single component until the absorber crossing.
  Mixture components{};
  auto& initial = components[0];
  initial.state = seed;
  initial.state.setXYZ(getCluster(mMaxLayerWithCl)->getXYZ());
  initial.state.resetCovariance(State::MaxErrSelRescale);
  int n = 1, hits = 0;
  bool afterAbsorber = mMaxLayerWithCl >= firstLayerAfterAbsorber;
  auto* prop = Propagator::Instance();
  auto opt = mPropOpt;
  opt.linRef = nullptr;
  for (int layer = mMaxLayerWithCl; layer >= mMinLayerWithCl; --layer) {
    const auto* hit = getCluster(layer);
    if (!hit) {
      continue;
    }
    // At the first upstream hit, propagateGSF brings each material hypothesis to the hit plane.
    const bool crossing = afterAbsorber && layer < firstLayerAfterAbsorber;
    if (crossing) {
      afterAbsorber = false;
      auto paths = propagateGSF(components[0].state, hit->getZ());
      n = paths.size;
      // Fill backwards so every branch inherits the original downstream chi2 history.
      for (int i = n - 1; i >= 0; --i) {
        components[i] = components[0];
        components[i].state = paths.data[i].state;
        components[i].logWeight = std::log(paths.data[i].weight);
      }
    }
    int survivors = 0;
    for (int i = 0; i < n; ++i) {
      auto& c = components[i];
      if ((crossing || prop->propagateToZ(c.state, hit->getZ(), opt)) &&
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
    // Each hit updates the branch likelihoods. Prune small posterior weights and renormalize.
    n = normalize(components, survivors, minWeight);
    if (!n) {
      return -1.f;
    }
    ++hits;
  }

  // Include the spread between branch means in the fitted covariance.
  auto result = collapse(components, n);
  if ((mPropagateToPrimVert && mIsPrimVertSet && !prop->propagateToZ(result, mPrimVertZ, opt)) || !na6p::gsf::valid(result)) {
    return -1.f;
  }
  seed = result;
  // Use the final branch probabilities for every hit so later hits can resolve earlier ambiguities.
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
