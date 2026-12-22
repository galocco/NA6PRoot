// NA6PCCopyright

#include "NA6PMatching.h"
#include "MuonGSFMatching.h"
#include <optional>
#include "NA6PLayoutParam.h"
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH2D.h>
#include <unordered_map>
#include <fairlogger/Logger.h>

#include <TMatrixD.h>
#include <TVectorD.h>

NA6PMatching::NA6PMatching(bool init) : NA6PReconstruction("Matching")
{
#ifdef _CHI2_TUNING_MODE_
  dbgStream = std::make_unique<NA6PTreeStreamRedirector>("matching_dbg.root");
#endif
  if (init) {
    initMatching();
  }
}

NA6PMatching::~NA6PMatching()
{
#ifdef _CHI2_TUNING_MODE_
  if (dbgStream) {
    dbgStream->Close();
  }
#endif
}

bool NA6PMatching::initMatching()
{
  mRecoParam = &NA6PRecoParam::Instance();
  if (!(mRecoParam->mtMaxMatchesPerTrack > 0)) {
    LOGP(fatal, "mtMaxMatchesPerTrack must be positive, {} was provided", mRecoParam->mtMaxMatchesPerTrack);
  }
  if (mRecoParam->mtUseGSF && mRecoParam->mtGSFPlugMode) {
    const auto& cfg = *mRecoParam;
    const int n = cfg.mtGSFPlugMaxComponents;
    if (cfg.mtGSFPlugMode < 1 || cfg.mtGSFPlugMode > 3 || n < 2 || n > na6p::gsf::MaxBranches ||
        !(cfg.mtGSFPlugMinWeight >= 0.f && cfg.mtGSFPlugMinWeight < 1.f / n) ||
        !(cfg.mtGSFPlugNSigma > 0.f && std::isfinite(cfg.mtGSFPlugNSigma))) {
      LOGP(fatal, "Invalid plug GSF settings. Use mode 1–3, 2–4 branches, 0 <= weight < 1/N and a positive finite boundary window");
    }
    if (cfg.mtDoOutwardInwardFit || cfg.mtUseLinRefInw) {
      LOGP(fatal, "Plug GSF requires an inward-only refit with independently propagated branch states");
    }
  } else if (mRecoParam->mtUseGSF) {
    const int n = mRecoParam->mtGSFNComponents;
    const float w = mRecoParam->mtGSFMinWeight;
    if (n < 1 || n > 3 || !(w >= 0.f && w < 1.f / n)) {
      LOGP(fatal, "GSF requires 1 to 3 components and 0 <= mtGSFMinWeight < 1/N");
    }
  }
  mTrackFitter = std::make_unique<NA6PFastTrackFitter>();
  mTrackFitter->enableMaterialCorrections();
  mTrackFitter->setPropagateToPrimaryVertex(false);
  mTrackFitter->setMaxPropagationStep(mRecoParam->maxPropagationStep);

  createTracksOutput();
  mNDOF = Propagator::Instance()->getNDOFTrack();
  return true;
}

void NA6PMatching::createTracksOutput()
{
  auto nm = fmt::format("Tracks{}.root", getName());
  mMatchedTrackFile = TFile::Open(nm.c_str(), "recreate");
  mMatchedTrackTree = new TTree(fmt::format("tracks{}", getName()).c_str(), fmt::format("{} Tracks", getName()).c_str());
  mMatchedTrackTree->Branch(getName().c_str(), &hMatchedTrackPtr);
  if (mReadMCTruth)
    mMatchedTrackTree->Branch(fmt::format("{}MCTruth", getName()).c_str(), &hMatchedTrkMCLabelsPtr);
  LOGP(info, "Will store {} tracks in {}", getName(), nm);
}

void NA6PMatching::writeTracks()
{
  if (mMatchedTrackTree) {
    mMatchedTrackTree->Fill();
    LOGP(info, "Saved {} tracks in tree with {} entries", mMatchedTracks.size(), mMatchedTrackTree->GetEntries());
  }
}

void NA6PMatching::closeTracksOutput()
{
  if (mMatchedTrackTree && mMatchedTrackFile) {
    mMatchedTrackFile->cd();
    mMatchedTrackTree->Write();
    delete mMatchedTrackTree;
    mMatchedTrackTree = nullptr;
    mMatchedTrackFile->Close();
    delete mMatchedTrackFile;
    mMatchedTrackFile = nullptr;
  }
}

void NA6PMatching::setVerTelTracks(std::vector<NA6PTrack>& tracks)
{
  hVerTelTrackPtr = &tracks;
}

void NA6PMatching::setMuonSpecTracks(std::vector<NA6PTrack>& tracks)
{
  hMuonSpecTrackPtr = &tracks;
}
void NA6PMatching::setVerTelTrackMCLabels(std::vector<NA6PMCComposedLabel>& trLab)
{
  hVerTelTrkMCLabelsPtr = &trLab;
}

void NA6PMatching::setMuonSpecTrackMCLabels(std::vector<NA6PMCComposedLabel>& trLab)
{
  hMuonSpecTrkMCLabelsPtr = &trLab;
}

void NA6PMatching::setMuonSpecClusters(std::vector<NA6PMuonSpecCluster>& clusters)
{
  hMuonSpecClusPtr = &clusters;
  for (size_t i = 0; i < clusters.size(); ++i) {
    clusters[i].setClusterIndex(static_cast<int>(i));
  }
}

void NA6PMatching::setVerTelClusters(std::vector<NA6PVerTelCluster>& clusters)
{
  hVerTelClusPtr = &clusters;
  for (size_t i = 0; i < clusters.size(); ++i) {
    clusters[i].setClusterIndex(static_cast<int>(i));
  }
}

void NA6PMatching::propToZMatching(std::vector<NA6PTrack>& tracks, float z, bool outer)
{
  // RSTODO consider propagation track copies. Or better, define outer ITS and inward MS tracks at the reference Z
  for (auto& track : tracks) {
    NA6PTrackParCov& trc = outer ? track.getOuterParam() : track;
    if (trc.isValid() && std::abs(trc.getZ() - z) > 1e-4) {
      if (!Propagator::Instance()->propagateToZ(trc, z, mTrackFitter->getPropOpt())) {
        trc.invalidate();
      }
    }
  }
};

void NA6PMatching::addClustersToFitter(const NA6PTrack& trk, const auto* clusPtr, int layerLimit)
{
  uint32_t cmap = trk.getClusterMap();
  for (int lr = 0; lr < std::min(layerLimit, NA6PTrack::kMaxLr); ++lr) {
    if (cmap & (1u << lr)) {
      mTrackFitter->addCluster((*clusPtr)[trk.getClusterIndex(lr)]);
    }
  }
}

void NA6PMatching::buildMatchingCandidates(int iMS)
{
  // Propagate each MS hypothesis once, before applying any VT compatibility cut.
  const auto& input = (*hMuonSpecTrackPtr)[mSelIDMS[iMS]];
  std::optional<na6p::gsf::Prediction> prediction;
  if (na6p::gsf::useMatching(*mRecoParam)) {
    if (!input.isValid() || (!mRecoParam->mtDoOutwardInwardFit && !input.getOuterParam().isValid())) {
      return;
    }
    prediction.emplace(input, mTrackFitter->getPropOpt(), *mRecoParam);
    if (!prediction->size) {
      return;
    }
  }
  const int count = prediction ? prediction->size : 1;
  auto state = [&](int i) -> const NA6PTrackParCov& {
    return prediction ? prediction->branches[i].state : static_cast<const NA6PTrackParCov&>(input);
  };
  // Search the envelope once. A VT track compatible with several components
  // must still consume just one slot in the per-MS candidate list.
  float low[na6p::gsf::MaxBranches], high[na6p::gsf::MaxBranches];
  for (int k = 0; k < count; ++k) {
    const auto& ms = state(k);
    const float err = std::sqrt(ms.getSigmaQ2Pxz2() + mRecoParam->mtPrelDiffMargin2[4]) * mRecoParam->mtPrelCurveNSigma;
    low[k] = ms.getQ2Pxz() - err;
    high[k] = ms.getQ2Pxz() + err;
  }
  const float minCurv = *std::min_element(low, low + count);
  const float maxCurv = *std::max_element(high, high + count);
  auto lower = std::partition_point(mSelIDVT.begin(), mSelIDVT.end(), [&](size_t id) { return (*hVerTelTrackPtr)[id].getOuterParam().getQ2Pxz() < minCurv; });
  auto upper = std::partition_point(lower, mSelIDVT.end(), [&](size_t id) { return (*hVerTelTrackPtr)[id].getOuterParam().getQ2Pxz() < maxCurv; });

  const size_t firstCandidate = mMatchRecords.size();
  size_t idWorst = firstCandidate;
  int nCand = 0;
  for (auto it = lower; it != upper; ++it) {
    const auto& vtTrackOut = (*hVerTelTrackPtr)[*it].getOuterParam();
    float chi2Crude = 0.f;
    std::array<float, 5> nsig2{};
    int branch = 0;
    for (; branch < count; ++branch) {
      if (vtTrackOut.getQ2Pxz() < low[branch] || vtTrackOut.getQ2Pxz() >= high[branch]) {
        continue;
      }
      const auto& ms = state(branch);
      chi2Crude = 0.f;
      for (int i = 0; i < mNDOF; ++i) {
        const auto dif = ms.getParam(i) - vtTrackOut.getParam(i);
        nsig2[i] = dif * dif / (ms.getCovMatElem(i, i) + vtTrackOut.getCovMatElem(i, i) + mRecoParam->mtPrelDiffMargin2[i]);
        if (nsig2[i] > mRecoParam->mtNSigma2Crude[i]) {
          chi2Crude = mRecoParam->mtMaxChi2Crude + 1.f;
          break;
        }
        chi2Crude += nsig2[i];
      }
      if (chi2Crude <= mRecoParam->mtMaxChi2Crude) {
        break;
      }
    }
    if (branch == count) {
      continue;
    }
    // The prefilter only gates the pair. Marginalize over all surviving MS
    // hypotheses, retaining their priors even when only one passed the gate.
    const auto& msTrack = state(branch);
    const float chi2Match = prediction ? prediction->score(vtTrackOut) : msTrack.getPredictedChi2(vtTrackOut);
    if (chi2Match < mRecoParam->mtMaxChi2Match) {
      if (nCand < mRecoParam->mtMaxMatchesPerTrack) {
        mMatchRecords.emplace_back(MatchRecord{.vtID = int(std::distance(mSelIDVT.begin(), it)), .msID = iMS, .chi2Match = chi2Match});
        if (chi2Match > mMatchRecords[idWorst].chi2Match) {
          idWorst = mMatchRecords.size() - 1;
        }
        nCand++;
      } else if (chi2Match < mMatchRecords[idWorst].chi2Match) { // substitute the old worst match
        mMatchRecords[idWorst] = MatchRecord{.vtID = int(std::distance(mSelIDVT.begin(), it)), .msID = iMS, .chi2Match = chi2Match};
        idWorst = firstCandidate;
        for (size_t i = firstCandidate + 1; i < mMatchRecords.size(); ++i) {
          if (mMatchRecords[i].chi2Match > mMatchRecords[idWorst].chi2Match) {
            idWorst = i;
          }
        }
      }
    }
#ifdef _CHI2_TUNING_MODE_
    std::vector<float> nsigcrude2(5);
    NA6PMCComposedLabel lblMS = (*hMuonSpecTrkMCLabelsPtr)[mSelIDMS[iMS]];
    for (int i = 0; i < 5; i++) {
      nsigcrude2[i] = nsig2[i];
    }
    (*dbgStream) << "match"
                 << "vtTrack=" << vtTrackOut << "msTrack=" << ((NA6PTrackParCov&)msTrack)
                 << "nsig2crude=" << nsigcrude2 << "chi2Match=" << chi2Match << "chi2Crude=" << chi2Crude
                 << "vtPartID=" << (*hVerTelTrkMCLabelsPtr)[*it] << "msPartID=" << lblMS
                 << "\n";
#endif
  }
}

std::unordered_map<NA6PMCComposedLabel, int> NA6PMatching::buildMCMatchingIndex()
{
  std::unordered_map<NA6PMCComposedLabel, int> vtByPid;
  vtByPid.reserve(hVerTelTrackPtr->size());

  for (size_t i = 0; i < hVerTelTrackPtr->size(); ++i) {
    const auto& vt = (*hVerTelTrackPtr)[i];
    NA6PMCComposedLabel lab = (*hVerTelTrkMCLabelsPtr)[i];
    if (lab.isFake() || vt.getNHits() < mRecoParam->mtMinVTHits) {
      continue;
    }
    // Prefer track with more hits if there are duplicates with same particle ID
    auto it = vtByPid.find(lab);
    if (it == vtByPid.end() || vt.getNHits() > (*hVerTelTrackPtr)[it->second].getNHits()) {
      vtByPid[lab] = static_cast<int>(i);
    }
  }
  return vtByPid;
}

void NA6PMatching::prefilterTracks()
{
  // the optimal is to work with measured parameters whose errors are normal
  // apply selections
  for (int i = 0; i < (int)hVerTelTrackPtr->size(); ++i) {
    const auto& track = (*hVerTelTrackPtr)[i];
    if (track.getOuterParam().isValid() && track.getNHits() >= mRecoParam->mtMinVTHits) {
      mSelIDVT.push_back(i);
    }
  }
  for (int i = 0; i < (int)hMuonSpecTrackPtr->size(); ++i) {
    const auto& track = (*hMuonSpecTrackPtr)[i];
    if (track.getNHits() >= mRecoParam->mtMinMSHits) {
      mSelIDMS.push_back(i);
    }
  }
  // sort in increasing curvature
  std::sort(mSelIDVT.begin(), mSelIDVT.end(), [&](const int i, const int j) { return (*hVerTelTrackPtr)[i].getOuterParam().getQ2Pxz() < (*hVerTelTrackPtr)[j].getOuterParam().getQ2Pxz(); });
  std::sort(mSelIDMS.begin(), mSelIDMS.end(), [&](const int i, const int j) { return (*hMuonSpecTrackPtr)[i].getQ2Pxz() < (*hMuonSpecTrackPtr)[j].getQ2Pxz(); });
}

bool NA6PMatching::fitAndStoreMatchedTrack(int vtIdx, int msIdx, float chi2Match)
{
  const NA6PTrack& vtTrk = (*hVerTelTrackPtr)[vtIdx];
  const NA6PTrack& msTrk = (*hMuonSpecTrackPtr)[msIdx];
  if (!mRecoParam->mtDoOutwardInwardFit && !msTrk.getOuterParam().isValid()) {
    return false;
  }
  mTrackFitter->cleanupAndStartFit();
  const auto& layout = NA6PLayoutParam::Instance();
  const int firstMID = layout.nVerTelPlanes + layout.nMSPlanes - 2;
  addClustersToFitter(vtTrk, hVerTelClusPtr, NA6PTrack::kMaxLr);
  addClustersToFitter(msTrk, hMuonSpecClusPtr, firstMID); // exclude the MID clusters

  auto& matchedTrack = mMatchedTracks.emplace_back();
  mTrackFitter->setMaxChi2Cl(mRecoParam->mtMaxChi2TrCl); // RSTODO make this general init
  int ndf = std::max(1, mTrackFitter->getNumberOfClusters() * 2 - mNDOF);
  auto refit = [&](int dir, bool useLinRef) {
    if (mRecoParam->mtUseGSF) {
      return mTrackFitter->fitMuonGSF(matchedTrack, dir, useLinRef, layout.nVerTelPlanes,
                                     mRecoParam->mtGSFNComponents, mRecoParam->mtGSFMinWeight,
                                     mRecoParam->mtGSFPlugMode ? mRecoParam : nullptr);
    }
    return mTrackFitter->fitSeed(matchedTrack, true, dir, useLinRef);
  };
  float chi2Out = -1.f, chi2Inw = -1.f;
  if (mRecoParam->mtDoOutwardInwardFit) {
    ((NA6PTrackParCov&)matchedTrack) = vtTrk;
    matchedTrack.setPID(PID::Muon);
    chi2Out = refit(1, mRecoParam->mtUseLinRefOut);
    if (chi2Out < 0 || chi2Out >= mRecoParam->mtMaxChi2NormRefit * ndf) {
      LOGP(warn, "Forward fit of matched track failed, skipping (MCTruth: VTID:{} MSID:{})", (*hVerTelTrkMCLabelsPtr)[vtIdx].asString(), (*hMuonSpecTrkMCLabelsPtr)[msIdx].asString());
      mMatchedTracks.pop_back();
      return false;
    }
  } else {
    ((NA6PTrackParCov&)matchedTrack) = msTrk.getOuterParam();
    matchedTrack.setPID(PID::Muon);
  }
  chi2Inw = refit(-1, mRecoParam->mtUseLinRefInw);
  if (chi2Inw < 0 || chi2Inw >= mRecoParam->mtMaxChi2NormRefit * ndf) {
    LOGP(warn, "Inward fit of matched track failed, skipping (MCTruth: VTID:{} MSID:{})", (*hVerTelTrkMCLabelsPtr)[vtIdx].asString(), (*hMuonSpecTrkMCLabelsPtr)[msIdx].asString());
    mMatchedTracks.pop_back();
    return false;
  }
  if (mRecoParam->mtPropagateMatchedTracksToPV && mPrimaryVertex) {
    Propagator::Instance()->propagateToZ(matchedTrack, mPrimaryVertex->getZ(), mTrackFitter->getPropOpt());
  }
  matchedTrack.setChi2Match(chi2Match);
  matchedTrack.setChi2Refit(chi2Inw);
  matchedTrack.setNClusters(mTrackFitter->getNumberOfClusters());
  matchedTrack.setIndexVT(vtIdx);
  matchedTrack.setIndexMS(msIdx);
  if (mReadMCTruth) {
    NA6PMCComposedLabel lblVT = (*hVerTelTrkMCLabelsPtr)[vtIdx];
    NA6PMCComposedLabel lblMS = (*hMuonSpecTrkMCLabelsPtr)[msIdx];
    NA6PMCComposedLabel lblGlo = lblMS;
    if (lblVT != lblMS)
      lblGlo.setFakeFlag();
    mMatchedTrkMCLabels.push_back(lblGlo);
  }

#ifdef _CHI2_TUNING_MODE_
  (*dbgStream) << "refit"
               << "vtTrack=" << ((NA6PTrackParCov&)vtTrk) << "msTrack=" << ((NA6PTrackParCov&)msTrk)
               << "chi2vec=" << mTrackFitter->getChi2Buffer() << "chi2Match=" << chi2Match
               << "chi2Out=" << chi2Out << "chi2Inw=" << chi2Inw
               << "vtPartID=" << (*hVerTelTrkMCLabelsPtr)[vtIdx]() << "msPartID=" << (*hMuonSpecTrkMCLabelsPtr)[msIdx]()
               << "\n";
#endif
  return true;
}

void NA6PMatching::runMCMatching()
{
  auto vtByPid = buildMCMatchingIndex();
  for (size_t msIdx = 0; msIdx < hMuonSpecTrackPtr->size(); ++msIdx) {
    const auto& msTrack = (*hMuonSpecTrackPtr)[msIdx];
    if (msTrack.getNHits() < mRecoParam->mtMinMSHits)
      continue;
    NA6PMCComposedLabel lblMS = (*hMuonSpecTrkMCLabelsPtr)[msIdx];
    if (lblMS.isFake())
      continue;

    auto it = vtByPid.find(lblMS);
    if (it == vtByPid.end())
      continue;

    int vtIdx = it->second;
    fitAndStoreMatchedTrack(vtIdx, msIdx, 0.0);
  }
}

void NA6PMatching::runDataMatching()
{
  mSelIDVT.clear();
  mSelIDMS.clear();
  mMatchRecords.clear();

  propToZMatching(*hVerTelTrackPtr, mRecoParam->mtZMatching, true);
  if (!na6p::gsf::useMatching(*mRecoParam)) {
    propToZMatching(*hMuonSpecTrackPtr, mRecoParam->mtZMatching, false);
  }
  prefilterTracks();

  for (int iMS = 0; iMS < (int)mSelIDMS.size(); iMS++) { // build matching candidates for each muon
    buildMatchingCandidates(iMS);
  }
  // candidates of each MS track, to store the ambiguity of the accepted match
  std::vector<std::vector<std::pair<int, float>>> candPerMS(mSelIDMS.size());
  for (const auto& mtc : mMatchRecords) {
    candPerMS[mtc.msID].emplace_back(mtc.vtID, mtc.chi2Match);
  }
  std::sort(mMatchRecords.begin(), mMatchRecords.end(), [](const auto& a, const auto& b) { return a.chi2Match < b.chi2Match; });
  // now we have select the best mutual matches, discarding already validated tracks
  for (const auto& mtc : mMatchRecords) {
    if (mSelIDVT[mtc.vtID] < 0 || mSelIDMS[mtc.msID] < 0) { // one of these tracke was already used for a match
      continue;
    }
    if (fitAndStoreMatchedTrack(mSelIDVT[mtc.vtID], mSelIDMS[mtc.msID], mtc.chi2Match)) { // register if good fit and flag tracks as used
      // ambiguity: only the other candidates of this MS track whose VT track is still available at the acceptance of this match
      // count as competitors (VT tracks already taken by better matches of other MS tracks are excluded; a candidate which failed
      // the refit is still available, and if its chi2 is lower than that of the accepted one the gap is negative)
      bool hasOther = false;
      float chi2Other = 0.f;
      for (const auto& cand : candPerMS[mtc.msID]) {
        if (cand.first != mtc.vtID && mSelIDVT[cand.first] >= 0 && (!hasOther || cand.second < chi2Other)) {
          chi2Other = cand.second;
          hasOther = true;
        }
      }
      mMatchedTracks.back().setChi2Gap(hasOther ? chi2Other - mtc.chi2Match : 99.f);
      mMatchedTracks.back().setNCandidates(std::min<int>(127, candPerMS[mtc.msID].size()));
      mSelIDVT[mtc.vtID] = -1;
      mSelIDMS[mtc.msID] = -1;
    }
  }
}

void NA6PMatching::runMatching()
{
  clearTracks();
  mMatchedTracks.reserve(hMuonSpecTrackPtr ? hMuonSpecTrackPtr->size() : 0);
  LOGP(info, "Process event with nVTTracks {} nMSTracks {}, primary vertex in z = {} cm",
       hVerTelTrackPtr ? hVerTelTrackPtr->size() : 0,
       hMuonSpecTrackPtr ? hMuonSpecTrackPtr->size() : 0,
       mPrimaryVertex ? mPrimaryVertex->getZ() : -999.);

  if (mMCMatching) {
    runMCMatching();
  } else {
    runDataMatching();
  }

  writeTracks();
}
