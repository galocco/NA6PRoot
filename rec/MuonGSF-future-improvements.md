# Muon GSF in NA6PRoot
## Future improvements for VT–MS matching

The first question is how much of the observed gain survives in the thermal dimuon mass spectrum. The second is how much comes from the material model and how much comes from the selection imposed by the matching score. These questions determine which changes to pursue next.

## 1. Reference for future comparisons

The independent sample contains 50,000 embedded thermal dimuons distributed over 100 lead–lead backgrounds. The reconstruction used five vertex telescope (VT) hits, four muon spectrometer (MS) hits, an inward-only refit and no muon identifier (MID) clusters. All methods used the same reconstructed input tracks and a matching cut of 15.

| Method | Muon efficiency | Muon purity | Muon fake | Pair efficiency | Pair purity | Pair fake |
|---|---:|---:|---:|---:|---:|---:|
| Kalman filter (KF) | 90.34% | 21.72% | 78.28% | 78.72% | 8.40% | 91.60% |
| Energy-loss GSF | 89.82% | 20.81% | 79.19% | 78.10% | 7.55% | 92.45% |
| Full plug GSF | 91.61% | 24.17% | 75.83% | 82.44% | 11.22% | 88.78% |

Efficiency counts recovered signal among 7,153 eligible muons or 484 eligible pairs. Eligibility requires clean standalone tracks on both sides for each daughter considered. Purity uses all accepted tracks or all opposite-sign pairs formed within each event. Every candidate outside the thermal signal counts as fake, including correctly reconstructed backgrounds. For pairs, both tracks must be correctly associated with the two distinct daughters of the same thermal dimuon.

The plug Gaussian sum filter (GSF) recovered 18 additional signal pairs and reduced the background by 997 pairs. The border region contributed 15 of the 18 net additional signal pairs. Candidates with unknown plug region accounted for 769 of the 997 fewer background pairs. Establishing their origin is a priority.

## 2. What the current matching cut measures

The reconstruction stores the matching score in `chi2Match`. It accepts scores below `mtMaxChi2Match` and processes candidates in increasing score order. Both selection and candidate ordering can affect the final yield.

For a proposed association, let $i$ label an MS prediction with weight $w_i$, mean state $m_i$ and covariance $C_i$. The VT track has mean state $v$ and covariance $V$ at the same plane. Define the residual $d_i$, combined covariance $S_i$ and squared distance $D_i^2$ by

$$
d_i=v-m_i,\qquad S_i=C_i+V,\qquad D_i^2=d_i^T S_i^{-1}d_i.
$$

The KF uses one squared distance. The plug GSF combines the predictions through

$$
L=\sum_i\frac{w_i\exp(-D_i^2/2)}{\sqrt{\det S_i}},\qquad
B_0=\sum_i\frac{w_i}{\sqrt{\det S_i}},\qquad
A=-2\ln(L/B_0).
$$

Here $L$ is the mixture likelihood up to a common constant. The reference $B_0$ sets every residual to zero. With one component the score $A$ equals the KF distance. With several components its distribution depends on the separation, width and weight of the predictions. The energy-loss GSF uses a different reference based on MS covariances alone. A threshold of 15 can therefore retain different fractions of genuine candidates.

## 3. First studies with the existing reconstruction

### 3.1 Measure the physics gain as a function of mass

Compare reconstructed yields, efficiency, purity and fake fraction in bins of dimuon invariant mass, transverse momentum, rapidity and opening angle. Use generated kinematics for efficiency and reconstructed kinematics for selected yields. Record migration between generated and reconstructed mass bins. Extend the comparison to different collision centralities where suitable samples exist.

For expected signal and background counts $S$ and $B$, report $S/B$ and the counting estimate $S/\sqrt{S+B}$. The raw embedded counts give 5.66 for KF and 6.69 for plug GSF. Translating this into sensitivity to the thermal spectrum requires realistic source rates, the uncertainty of background subtraction and correlations between pairs sharing a track or collision. Evaluate the precision and bias of the extracted thermal yield in each mass interval. For a temperature measurement, repeat the spectrum fit with both reconstructions.

### 3.2 Identify which backgrounds disappear

Match candidates between methods using the event and track identities. Count gains and losses separately. Label each track by physical origin, including thermal decay, pion or kaon decay and hadron penetration. Record the quality of the standalone tracks and the correctness of their VT–MS association independently. For pairs, count zero, one or two genuine signal daughters and flag incorrect associations on either leg.

For candidates with unknown region, record missing VT5 hits, missing MS1 hits, unreliable truth labels and propagation failures. Keep all of them in inclusive totals. Check whether a reduction in a particular background comes from rejecting a wrong association or from rejecting a correctly reconstructed background particle. These mechanisms call for different changes to the reconstruction.

### 3.3 Calibrate the score and isolate the effect of splitting

Retain cut 15 as the common reference. On separate tuning backgrounds scan the threshold for each method and compare efficiency at equal purity and purity at equal efficiency. Evaluate both tracks and pairs. Record the fraction of true candidates retained after preliminary selection, score selection, competition for a shared track and final refit.

Compare the KF, plug propagation with splitting disabled, the merged plug mixture and the full mixture. For each configuration record the best and second-best scores, the number of candidates and the rank of the true partner. This distinguishes improved propagation from changes in ranking and threshold acceptance.

## 4. Algorithm changes to investigate

### 4.1 Include the probability of accidental associations

Estimate how densely unrelated VT tracks populate the matching plane near each MS prediction. One approach is to combine tracks from different collisions with similar vertex positions and occupancy. Validate this estimate against known unrelated tracks in simulated events, particularly where tracks from a common collision are correlated.

For each candidate $j$, let $f_s(v_j)$ be the normalized signal density from the propagated mixture and $f_b(v_j)$ the density of unrelated candidates in the same coordinates and selection. Study the likelihood ratio

$$
\Lambda_j=\frac{f_s(v_j)}{f_b(v_j)}.
$$

A large ratio favours a genuine association. Include the possibility that the correct partner is absent. Calibrate its prior probability using the standalone reconstruction efficiency and candidate acceptance. A likelihood ratio alone does not give a posterior match probability. Compare the resulting assignments with the present ordering while enforcing the same rules for shared tracks. Assess performance versus occupancy and candidate multiplicity.

### 4.2 Check the material model and covariance estimates

For each state coordinate $k$, compare the fitted value $x_k$ with the simulated value $x_k^{\mathrm{true}}$ at the same plane. With fitted covariance $C$, the pull is

$$
u_k=\frac{x_k-x_k^{\mathrm{true}}}{\sqrt{C_{kk}}}.
$$

Use the NA6PRoot state $(x,y,t_x,t_y,q/p_{XZ})$, where $p_{XZ}=\sqrt{p_x^2+p_z^2}$, $t_x=p_x/p_{XZ}$ and $t_y=p_y/p_{XZ}$. Inspect pull means, widths and tails before and after candidate selection. For the full mixture check the fraction of true values within the predicted 68% and 95% probability intervals. Examine tracks far from the plug, at the border and inside it, with particular attention to the limited sample of 73 eligible inside pairs.

| Proposed change | Diagnostic motivating the change |
|---|---|
| Integrate several trajectories across a slice | Predicted crossing probabilities disagree with simulated material histories near an edge. |
| Model a narrow scattering core and a broad tail | Direction residuals have excess tails at fixed material thickness and momentum. |
| Condition energy-loss fluctuations on the material path | Inverse-momentum residuals remain asymmetric within a path class. |
| Compare four and eight components and vary pruning | Results depend on which low-weight paths survive successive slices. |
| Use full covariance information to select components for merging | Merging alternatives with different correlations degrades prediction or coverage. |

Change one feature at a time. Compare the resulting gains with the additional processor time and check that material fluctuations already included in the propagation covariance are counted only once.

## 5. Validation before adoption

Freeze the model and thresholds before evaluating a new set of collision backgrounds. Keep all signal replicas of a given background in the same sample. Estimate paired confidence intervals by resampling whole backgrounds with the same draws for each method. Report inclusive and regional results, the number of unclassified candidates and the uncertainty on the physics observable.

Measure matching time per event, the number of surviving components and the fraction of tracks that split. The earlier cut-15 run took 289 seconds for KF and 320 seconds for full plug GSF over 100,000 events, including input and output. Use the same hardware and event ordering for timing comparisons.

The adoption decision should depend on the precision and bias of the thermal measurement, with single-muon and pair efficiency, purity, fake fraction and processing cost reported alongside it.

## References within NA6PRoot

The study and its definitions are in `rec/MuonGSF-paper.md`. The background-level counts are in `rec/MuonGSF-validation.csv` and `rec/MuonGSF-pairs.csv`. The matching score is implemented in `rec/src/NA6PMuonGSF.cxx`, candidate selection in `rec/src/NA6PMatching.cxx` and material splitting in `rec/src/MuonPlugGSF.cxx`.
