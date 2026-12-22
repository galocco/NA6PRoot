# Muon Gaussian sum matching and inward refit

Enable the energy-loss model with `na6prec --configKeyValues 'reco.mtUseGSF=true'` alongside your usual reconstruction arguments. The default remains the KF. In mode 0, set `reco.mtGSFNComponents` to 1 for the original KF, 2 for the two-Gaussian fit or 3 for the default mixture. The posterior pruning threshold `reco.mtGSFMinWeight` defaults to 0.00001 and must be in [0, 1/N).

## Adaptive absorber plug model

For the inward-only four-plane reconstruction, enable `reco.mtUseGSF=true` and `reco.mtGSFPlugMode=1`. The geometry mixture replaces the energy-loss mixture. Each branch retains the usual KF material corrections. The default configuration remains unchanged unless the new mode is selected.

| `mtGSFPlugMode` | Behavior when GSF is enabled |
|---:|---|
| 0 | Existing energy-loss GSF |
| 1 | Carry material hypotheses through VT matching and hit updates |
| 2 | Merge into a single Gaussian at the matching plane and again before the first VT update in the independent refit |
| 3 | Use the nominal KF state with only the estimated additional path-loss variance in C44 |

Use `mtGSFMatching=true`, `mtDoOutwardInwardFit=false` and `mtUseLinRefInw=false`. The MS part of the track is fitted on four planes without MID. Neither geometry prediction nor refitting needs MC. The filter obtains the front absorber slice positions, thicknesses, plug media, outer radii and inner holes from the loaded layout. The muon wall is excluded.

At the downstream face of each plug slice, project to the slice midpoint using the local tangent. Let h be the gradient of radius in the five-parameter state, σ² = hᵀ C h, v = C h / σ and d = (r − R) / σ. The two sides have probabilities Φ(−d), Φ(d). For each side let s be −φ(d)/Φ(−d) inside or φ(d)/Φ(d) outside. The conditional mean is x + s v and covariance is C − s(s + d) vvᵀ. This retains position, angle and curvature correlations. The incoming moments are recovered by merging both children before propagation.

The radial projection is a local approximation. Near the axis the tangent is ill-defined, and at most one boundary is split per slice, with the outer edge tried first. The default `mtGSFPlugNSigma=3` screens distant boundaries. Both children must have absolute weight at least `mtGSFPlugMinWeight=0.005`. Otherwise the parent is kept intact. The same threshold prunes small posteriors after measurements. Each child navigates the actual TGeo material through the slice using the existing field propagation. On reaching the next face, merge nearby branches by weighted diagonal separation while preserving the full first and second moments. Fixed-size buffers allow up to four retained paths (`mtGSFPlugMaxComponents`, range 2–4) and eight temporary children. The material histories are correlated through their propagated states. Repeated truncation and merging approximate the joint path distribution.

The curvature windows and diagonal cuts are evaluated for each branch. The candidate score is −2 log of the ratio of the prior-weighted likelihood to its value with every branch residual set to zero, using the same combined MS and VT covariances in the numerator and denominator. Identical branches reproduce the KF χ². In mode 3 the radial variance estimate uses the variance of accumulated energy restoration across the paths, including the variance retained at merges. This control uses the nominal KF trajectory and adds only the corresponding curvature variance. It is separate from the earlier chord-based radial approximation.

### Operating points tested on the thermal sample

Use the repository reconstruction INI and the four-plane inputs below. Apply these overrides with `--configKeyValues "$plugCuts"`. Choose 14.5 for higher purity or 18.5 for the higher-efficiency comparison. The looser refit limits are part of the previous tuned KF baseline. Neither operating point has been validated for arbitrary geometries or three-hit VT tracks.

```bash
plugCuts='reco.mtUseGSF=true;reco.mtGSFPlugMode=1;reco.mtGSFMatching=true;reco.mtDoOutwardInwardFit=false;reco.mtUseLinRefInw=false;reco.mtMinVTHits=5;reco.mtMinMSHits=4;reco.mtMaxChi2TrCl=100;reco.mtMaxChi2NormRefit=10;reco.mtMaxChi2Crude=40;reco.mtMaxChi2Match=14.5'
for i in 0 1 2 3 4; do plugCuts+=";reco.mtNSigma2Crude[$i]=25"; done
```

All metrics below are for single thermal muons. The validation backgrounds have been used in earlier studies. There are 100,000 generated muons and 7,062 with independent clean VT and MS tracks passing the hit cuts. Purity is measured among assignments to genuine thermal MS tracks. The 18.5 cut was selected using the KF purity target on the other 500 backgrounds. Thresholds for the controls were selected the same way. The 14.5 fixed-cut comparison uses two different score distributions.

| Method | Cut | Correct | Fake | Generated efficiency | Conditional efficiency | Purity | Fake fraction |
|---|---:|---:|---:|---:|---:|---:|---:|
| Tuned KF | 14.5 | 6,274 | 2,662 | 6.274% | 88.84% | 70.21% | 29.79% |
| Energy-loss GSF | 14.6 | 6,268 | 2,687 | 6.268% | 88.76% | 69.99% | 30.01% |
| Extra curvature variance | 12.9 | 6,265 | 2,613 | 6.265% | 88.71% | 70.57% | 29.43% |
| Moment-matched plug | 14.0 | 6,486 | 2,780 | 6.486% | 91.84% | 70.00% | 30.00% |
| Full plug mixture | 18.5 | 6,557 | 2,764 | 6.557% | 92.85% | 70.35% | 29.65% |
| Full plug mixture | 14.5 | 6,424 | 1,801 | 6.424% | 90.97% | 78.10% | 21.90% |

At 18.5 the paired increase over KF was 283 correct matches, with a 95% background bootstrap interval of [241, 325]. At 14.5 the increase was 150 [108, 191] and the purity change was +7.89 percentage points [7.22, 8.57]. Both cuts were confirmed with direct runs. Suppressing splits with a negligible boundary window at 14.5 reproduced the KF correct yield with one additional fake. The split-disabled control tests the effect of stopping the propagator at slice faces. Summed matching CPU over the full sample was 266 s for KF and 305 s for the full mixture at 18.5, including event I/O.

| Estimated tungsten path | Eligible | KF correct | Plug 14.5 correct | Plug 18.5 correct |
|---|---:|---:|---:|---:|
| Crosses a cylindrical boundary | 1,121 | 824 | 896 | 945 |
| Inside for part of a slice without a radial crossing | 24 | 20 | 19 | 19 |
| Outside within 1 cm | 1,050 | 893 | 951 | 971 |
| Outside at least 1 cm away | 4,867 | 4,537 | 4,558 | 4,622 |

The path estimate uses incident simulated hits at VT5 and MS1, extrapolated to the two absorber faces. It tests a straight chord against the inner and outer radii at each tungsten slice's faces. This is a proxy for an unobserved trajectory. Of the 788 missed by the tuned KF, 297 cross a boundary and 161 others lie within 1 cm, including the five inside misses. All eligible muons have a path estimate. Assignments lacking a usable chord still count in the overall fake rate.

### Reproduce the checks

Run the following from the source directory after building and sourcing the environment.

```bash
root -l -b -q -e 'gSystem->Load("librecLib");' test/testMuonPlugGSF.C
root -l -b -q -e 'gSystem->Load("librecLib");' 'test/testMuonPlugTransport.C("layout.ini","geometry.root")'
```

Use the single-muon scan layout below with `kfcheck`, `kfmax` and `gsfmax2`. Generate `gsfplug1`, `gsfplug2` and `gsfplug3` with the corresponding mode and the same max-stage cuts, keeping the initial matching threshold at 40 for the scan. Use the same event ordering and the four-plane MS tree for all runs. From a directory containing layout.ini, geometry.root, HitsVerTel.root, HitsMuonSpecModular.root, TracksVerTel.root and TracksMuonSpec.root, run

```bash
truth="$repo/long_checks/eloss-scan/benchmark/work"
root -l -b -q -e 'gSystem->Load("librecLib");' "$repo/test/traceMuonPlug.C(\"$truth\")"
python3 "$repo/test/compareMuonPlugGSF.py" "$work" --paths plug-paths.csv --truth "$truth" --vt TracksVerTel.root
```

## Inward-only MS extrapolation and matching (energy-loss model)

The default VT–MS refit is inward-only (`mtDoOutwardInwardFit=false`). The four-plane standalone MS tracker still produces the MS4 seed. Its measurements are downstream of the front absorber. With `mtUseGSF=true` and two or three components, matching now propagates the fitted MS1 state through the absorber to the VT matching plane separately for each hypothesis. This happens before the first VT compatibility cut. The MS4 seed remains unchanged. Set `mtGSFMatching=false` to reproduce the earlier refit-only GSF.

The search covers the union of component curvature windows. A pair passing any component's diagonal prefilter is scored once using all propagated branches. For branch prior w, MS covariance C, VT covariance V and residual d, define

```text
L = sum_i w_i exp(-0.5 d_i^T (C_i + V)^-1 d_i) / sqrt(det(C_i + V))
B = sum_i w_i / sqrt(det(C_i))
score = -2 log(L / B)
```

B is a VT-independent upper bound for a given MS track. The determinant term penalizes poorly constrained VT candidates. Normalization affects ordering across different MS tracks. The code uses Cholesky solves and log-space summation. The score replaces matching χ² for the cut, ranking, ambiguity gap and `getChi2Match()` in this mode. It is not χ² distributed. The final inward refit replays the MS and VT hits from MS4 with fresh mixture priors to avoid applying the VT evidence twice.

### Inward-only validation without MID

The same 50,000 held-out thermal events and five VT plus four MS hits were used for each row. The match cut 14.6 was selected for inclusive track purity on the other 50,000 events. The single-muon purity below is specific to thermal MS tracks. The pair fake fraction counts opposite-sign pairs with at least one incorrect match. Signal purity also excludes correctly matched combinatorial backgrounds.

| Method | Cut | Correct thermal muons | Muon purity | True pairs / all OS | Pair efficiency | Pair purity | Pair fake fraction |
|---|---:|---:|---:|---:|---:|---:|---:|
| KF | 15 | 6,108 | 70.21% | 342 / 3,703 | 0.684% | 9.24% | 78.99% |
| Refit-only GSF | 15 | 6,134 | 69.91% | 344 / 3,792 | 0.688% | 9.07% | 79.14% |
| Early GSF | 15 | 6,154 | 69.55% | 351 / 3,929 | 0.702% | 8.93% | 79.64% |
| Early GSF | 14.6 | 6,140 | 70.16% | 351 / 3,807 | 0.702% | 9.22% | 79.17% |

The paired 95% background bootstrap interval for the nine additional pairs versus KF at 14.6 is [−1, 19]. At cut 15 the difference relative to refit-only GSF is seven pairs [−2, 16]. The sample does not establish a gain. At 15, summed matching CPU on the full sample was 265 s for KF, 307 s for refit-only GSF and 334 s for early GSF. The one-component regression reproduced the inward KF records on both resonance samples.

## Refit model

The refit uses the existing cluster list, excluding MID. Each enabled pass starts with a single state and the standard covariance reset. At the first change between VT and MS layers, it branches once, even if layers are missing. Each branch has its own linearization reference. The inward pass starts from the collapsed outward seed or the MS outer parameter and uses fresh priors.

For a nominal positive Bethe–Bloch loss L in GeV the component mean is scale × L and its variance is noise² × L. Both accumulate along the material steps between the two detector systems. The transport subtracts energy outward and restores it inward. It linearizes q/pXZ at fixed step loss including the ty derivative, transforms scattering noise, and replaces the nominal straggling term during the crossing. It neglects the momentum derivative of the stopping power. Other segments retain normal material corrections.

Each surviving component receives the Gaussian innovation likelihood including the determinant. Failed propagation, failed updates, invalid covariance or a failed hit cut remove that component. Weights are normalized after pruning. The returned state and packed covariance include the spread between components. The final posterior weights also average the per-hit χ² values for the existing refit cut and diagnostic buffer. This score is a selection statistic without an exact χ² distribution.

## Calibration and checks

The coefficients in `NA6PMuonGSF.cxx` use the local closure study's pr5 diagnostics. The fit uses 6,197 crossings for training and 6,262 for validation, split by background event. The calibration uses MS-side momentum bins below and above 5 GeV/c. Outward propagation uses 6.35 GeV/c at the VT side as an approximate equivalent threshold. The broad term includes reconstruction and path errors. Recalibrate for materially different geometries or simulation settings. No calibration files or MC labels are needed at runtime.

After building and sourcing the installation environment, run the checks below. The Python comparisons require NumPy and PyROOT. The closure data and matching trees are external inputs. Generate the three matching trees in separate directories with the same inputs and settings, varying only the GSF switch and component count.

```sh
root -l -b -q test/testMuonGSF.C
root -l -b -q -e 'gSystem->Load("librecLib");' test/testMuonGSFMatching.C
python3 test/calibrateMuonGSF.py studies/closure/work/pr5
python3 test/compareMuonGSF.py MCKine.root kf/TracksMatching.root gsf/TracksMatching.root one/TracksMatching.root
python3 test/compareMuonGSFEmbedded.py studies/closure/work/pr5 --kf kf/TracksMatching.root --gsf gsf/TracksMatching.root
```

The first comparison expects signal-only dimuon events. The embedded comparison expects the closure study's 100,000 events in order. It counts valid, non-fake output labels as correct. The high-loss subset uses the upper decile of excess loss determined on training backgrounds. The optional tighter match cut is selected on training backgrounds in steps of 0.1 and applied to the accepted matches in validation. Candidate ordering is by increasing matching score.

## Earlier four-plane study without MID, refit-only GSF

Commit `87610e36` already excludes MID clusters from the combined refit. The MS-only tracker now also saves its outer state at the last MS tracking plane when MID association is disabled. The previous J/ψ and ω input files stored valid outer states at 789.47 cm. The previous embedded file stored them at 593 cm but the six-hit selection required MID associations. The two-pass fit starts from VT. Only the inward-only variant directly uses the stored MS outer seed.

Regenerate MS tracks from clusters before matching. Use `config/reco/reconstruction_params.ini` with four MS tracking layers, four required MS hits and both MID switches off. For comparability with the previous matching study, override `reco.mtMinVTHits=5`. The shipped INI otherwise accepts three VT hits. Keep the existing mixture coefficients fixed across runs. They were calibrated on the earlier MID-selected sample. No new MID association or MID measurement enters this reconstruction.

For the early matching comparison above, set `reco.mtGSFMatching=true` and run only `both=false` in the loop below. With the ROOT environment set up, run in a fresh directory containing the input geometry, layout, MC, cluster and VT track files. Replace the path to the reconstruction INI as needed.

```bash
common=(--disable-write-ini --load-ini na6pLayout.ini --load-recoparam "$repo/config/reco/reconstruction_params.ini"
        --doHitsToRecPoints false --doTrackletVertex false --doVTTracking false)
na6prec "${common[@]}" --doMSTracking true --doMatching false
for both in true false; do
  for gsf in false true; do
    na6prec "${common[@]}" --doMSTracking false --doMatching true \
      --configKeyValues "reco.mtMinVTHits=5;reco.mtGSFMatching=false;reco.mtUseGSF=$gsf;reco.mtDoOutwardInwardFit=$both"
    mv TracksMatching.root "match-$both-$gsf.root"
  done
  python3 "$repo/test/compareThermalMuonGSF.py" --truth "$repo/long_checks/eloss-scan/benchmark/work" \
    --ms TracksMuonSpec.root --vt TracksVerTel.root --kf "match-$both-false.root" --gsf "match-$both-true.root"
done
```

All 159,330 embedded MS tracks had exactly the four MS layers. All 158,707 valid outer states were at 593 cm. The remaining 623 were invalid and were excluded from inward-only seeding. Each combined fit used nine clusters. The following validation counts use 50,000 generated thermal dimuons from held-out backgrounds.

A correct match requires clean, equal VT and MS truth labels. Single-muon purity uses reconstructed matches with a clean thermal MS label. Pair purity is the fraction of all reconstructed opposite-sign pairs formed by both correctly matched thermal daughters. Pair fake fraction counts opposite-sign pairs containing at least one incorrect match. Correctly matched combinatorial background explains why pair purity and fake fraction need not sum to 100%.

| Passes | Filter | Match χ² cut | Correct thermal muons | Muon purity | True pairs / all OS | Pair efficiency | Pair purity | Pair fake fraction |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Both | KF | 15 | 5,925 | 83.58% | 315 / 1,873 | 0.630% | 16.82% | 61.72% |
| Both | GSF | 15 | 6,149 | 76.91% | 340 / 2,683 | 0.680% | 12.67% | 71.41% |
| Both | GSF | 9.7 | 5,790 | 82.06% | 313 / 1,870 | 0.626% | 16.74% | 63.53% |
| Both | GSF | 8.9 | 5,652 | 82.98% | 298 / 1,697 | 0.596% | 17.56% | 61.40% |
| Inward | KF | 15 | 6,108 | 70.21% | 342 / 3,703 | 0.684% | 9.24% | 78.99% |
| Inward | GSF | 15 | 6,134 | 69.91% | 344 / 3,792 | 0.688% | 9.07% | 79.14% |
| Inward | GSF | 14.9 | 6,129 | 70.00% | 343 / 3,768 | 0.686% | 9.10% | 79.06% |

The tuning backgrounds selected 9.7 for inclusive track purity and 8.9 for pair fake fraction in the two-pass fit. The latter changed the true pair count by −17 relative to KF, with a paired 95% background bootstrap interval of [−33, −1]. At cut 15 the difference was +25 [13, 37] for both passes and +2 [−2, 6] for inward-only. Intervals condition on the chosen thresholds. Summed matching CPU on all 100,000 events was 293 s for the two-pass KF and 355 s for the two-pass GSF.

For each of the 10,000-event signal-only samples, all valid outer states were at MS4 and the one-component fit reproduced the KF records exactly. At cut 15 the two-pass J/ψ comparison gave 6,105 → 6,261 correctly labelled muons and 20 → 21 fake labels. The ω comparison gave 2,639 → 2,795 and 15 → 17 respectively. On common pairs, mass widths (half the 84th–16th percentile range) were 34.26 → 34.62 MeV/c² for J/ψ and 9.97 → 10.35 MeV/c² for ω.

## Single thermal muon tuning

The objective is to maximize correct thermal matches at or above the baseline KF thermal purity on the tuning backgrounds (70.72%). The previous 500/500 background split was retained. The validation backgrounds have been studied previously, so a new simulation sample would be needed for independent confirmation. The fit remains inward-only with five VT and four MS hits, no MID, and unchanged energy-loss coefficients.

| Method | Correct / fake | Generated efficiency | Conditional efficiency | Purity | Fake fraction |
|---|---:|---:|---:|---:|---:|
| Original KF | 6,108 / 2,592 | 6.108% | 86.49% | 70.21% | 29.79% |
| Previous three-component GSF | 6,140 / 2,612 | 6.140% | 86.94% | 70.16% | 29.84% |
| Tuned KF | 6,274 / 2,662 | 6.274% | 88.84% | 70.21% | 29.79% |
| Tuned two-component GSF | 6,268 / 2,687 | 6.268% | 88.76% | 69.99% | 30.01% |

The validation denominator is 100,000 generated thermal muons. Of these, 7,062 distinct muons have clean independent VT and MS tracks passing the hit requirements before checking outer parameters or applying any compatibility cuts. Those 7,062 form the conditional denominator, including 19 with unavailable outer states. Purity uses all matches with a clean thermal MS label. The VT label must also be clean and equal to the MS label to count as correct.

The gain is largely attributable to relaxed gates. Compared with the previous GSF, the tuned GSF recovered 128 extra muons (paired background bootstrap 95% interval +101 to +155). Relative to the tuned KF the difference was −6 (−32 to +20). These intervals condition on the selected configurations. The KF is the simpler choice for this sample. The scan does not establish a GSF advantage.

### Reproduce the selected configurations

Use the four-plane input files and the repository reconstruction INI as above. Append one of the following options to the matching command. The first is for KF and the second for GSF.

```bash
commonCuts='reco.mtDoOutwardInwardFit=false;reco.mtMinVTHits=5;reco.mtMinMSHits=4;reco.mtMaxChi2TrCl=100;reco.mtMaxChi2NormRefit=10;reco.mtMaxChi2Crude=40'
for i in 0 1 2 3 4; do commonCuts+=";reco.mtNSigma2Crude[$i]=25"; done
kfCuts="$commonCuts;reco.mtUseGSF=false;reco.mtMaxChi2Match=14.5"
gsfCuts="$commonCuts;reco.mtUseGSF=true;reco.mtGSFMatching=true;reco.mtGSFNComponents=2;reco.mtMaxChi2Match=14.6"
# Pass --configKeyValues "$kfCuts" or --configKeyValues "$gsfCuts".
```

These settings are experimental. The looser cuts can accept poor individual fits. The optimization did not constrain momentum resolution, dimuon purity or the quality of nonthermal tracks. Production defaults are unchanged by this scan.

### Scan inputs

For each row below, run KF, two-component and three-component GSF with `mtMaxChi2Match=40`. Name their directories `kf<stage>`, `gsf<stage>2` and `gsf<stage>3`. The two references `kfcheck` and `gsf146` use the first row with match thresholds 15 and 14.6 respectively. Store 16 consecutive 6,250-event matching files per directory, numbered 0 through 15.

| Stage | Per-coordinate squared limit | Total crude limit | Cluster χ² limit | Refit χ²/ndf limit |
|---|---:|---:|---:|---:|
| scan | 9 | 25 | 12 | 2.5 |
| wide | 9 | 25 | 25 | 5 |
| open | 16 | 40 | 25 | 5 |
| loose | 9 | 25 | 100 | 10 |
| max | 25 | 40 | 100 | 10 |

Run `python3 test/tuneThermalMuonGSF.py "$work" --truth long_checks/eloss-scan/benchmark/work --vt "$vt"` with the common MS tree in `$work/TracksMuonSpec.root`. The script scans score thresholds in increments of 0.1. It also tests an optional post-assignment penalty of 0, 2, 4, 6 or 8 times the natural logarithm of the candidate count at the loose threshold. That penalty raised validation yields but lowered GSF purity to 69.36%, so it is excluded from the recommended settings.
