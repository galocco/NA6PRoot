# Following a muon through the absorber
## Gaussian sum filtering for track matching in NA6PRoot

### Abstract

A muon leaves a sequence of measured positions on each side of an absorber. To join the two sequences, we must infer what happened in the unmeasured material between them. Near the edge of a dense tungsten insert, two paths consistent with the downstream measurements can imply quite different amounts of energy loss and scattering. A Gaussian sum filter (GSF) carries several such predictions forward in the calculation. Each has an uncertainty and a probability weight that changes as measurements arrive. Part I develops the method from a single position measurement, then derives the boundary calculation and explains how NA6PRoot uses it. Part II evaluates the method on simulated thermal muons and examines where it helps and where ambiguities remain.

# Part I · From a measured position to a material history

## 1. The missing part of the track

A charged particle passing through a detector plane produces a localized signal. Neighbouring signals are grouped into a **cluster**, which provides a measured position, or **hit**, with a finite precision. A **track** is an estimate of the particle's position, direction and momentum obtained from several hits.

In the apparatus considered here, the **vertex telescope (VT)** measures particles near their production point. An **absorber** removes many particles that would otherwise reach the **muon spectrometer (MS)**. Muons can traverse the absorber and leave a second track in the MS. Many particles emerge from a single nuclear collision, so several VT tracks may be plausible partners for one MS track.

| Order along the muon's flight | Production point | VT1 to VT5 | Front absorber | MS1 to MS4 |
|---|---|---|---|---|
| Information available | Collision location | Upstream hits | Material map, no tracking hits | Downstream hits |
| Inward calculation, read right to left | Estimate at the vertex | Compare and update | Infer possible paths | Start from the MS track |

The numbers label detector planes in increasing distance from the production point. **Inward** means calculating backwards along the flight path. A muon loses energy going through matter, so the inward calculation restores an estimate of that energy. Many small deflections from interactions with matter, called **multiple scattering**, also make its earlier direction uncertain. We can estimate their spread, even though we cannot undo each deflection.

The absorber includes a **plug**, a dense insert around the beam axis. A small uncertainty in direction at MS1 can determine whether a path passes through tungsten or through the surrounding material. The plug dimensions are known in this model. The uncertainty concerns which material the muon traversed.

Two decisions follow. **Matching** selects a VT partner for the MS track, or rejects the proposed association. **Refitting** uses the individual hits of an accepted pair to estimate one trajectory. If the correct VT track is rejected during matching, an improved refit cannot recover it. The material model must therefore enter before the first matching cuts.

## 2. How one prediction becomes a Gaussian sum

### 2.1 A single measurement

Suppose we want to estimate one horizontal coordinate $u$ in centimetres. A **Gaussian** is a bell-shaped probability density. Its mean $m$ locates its centre and its standard deviation $s$ gives its width. The variance $s^2$ measures the squared spread. We write the density as

$$
\mathcal N(u\mid m,s^2)=
\frac{1}{\sqrt{2\pi}\,s}\exp\!\left[-\frac{(u-m)^2}{2s^2}\right].
$$

Here $\pi$ is the circle constant and $\exp$ is the natural exponential. The area under the curve over an interval gives the probability that the position lies in that interval.

A **Kalman filter (KF)** alternates two operations. It predicts the track at the next plane, including uncertainty acquired on the way. It then corrects the prediction using the measurement. If the predicted position is $m$ with uncertainty $s$ and an independent hit gives position $a$ with uncertainty $b$, the difference $a-m$ is the **residual**. Its variance is $s^2+b^2$. The updated mean $m'$ and variance $s'^2$ are

$$
K=\frac{s^2}{s^2+b^2},\qquad
m'=m+K(a-m),\qquad s'^2=(1-K)s^2.
$$

The **gain** $K$ is the fraction of the residual used to move the prediction. Equal uncertainties give $K=1/2$. A very precise hit gives $K$ close to one. The filter repeats this calculation at successive planes.

### 2.2 Several plausible paths

A GSF keeps a collection of Gaussian predictions called **components**. For $M$ components, indexed by $i$, the probability density $p(u)$ is

$$
p(u)=\sum_{i=1}^{M}w_i\,\mathcal N(u\mid m_i,s_i^2),
\qquad w_i\geq 0,\qquad \sum_{i=1}^{M}w_i=1.
$$

Each component has its own mean $m_i$, variance $s_i^2$ and weight $w_i$. A weight describes how much probability the model assigns to that alternative. All components concern the same muon. A component can represent several similar paths after they have been combined.

Each component receives its own Kalman correction. The GSF also asks how well each component predicted the hit. The **likelihood** $\ell_i$ is the predicted density of observing $a$ under component $i$. Bayes' rule converts the weights before the hit (**priors**) to weights after the hit (**posteriors**),

$$
\ell_i=\mathcal N(a\mid m_i,s_i^2+b^2),\qquad
w'_i=\frac{w_i\ell_i}{\sum_{j=1}^{M}w_j\ell_j}.
$$

The index $j$ runs over the same alternatives as $i$. The denominator makes the updated weights sum to one. A component that predicts several successive hits well can come to dominate the estimate.

### 2.3 Worked example with two paths

Consider a prediction centred exactly on a cylindrical boundary, with a radial standard deviation of 0.50 cm. Symmetry gives each side half the probability. The mean offsets of the two halves are $\pm 0.50\sqrt{2/\pi}=\pm 0.399$ cm. Section 3 derives the general calculation.

Suppose the two paths now predict horizontal positions of −0.60 and +0.60 cm, each with a standard deviation of 0.30 cm. Their average is zero. A single Gaussian with the same variance would peak at zero, precisely where the two-path prediction has a dip. A hit arrives at +0.60 cm with a measurement uncertainty of 0.30 cm.

| Calculation | First path | Second path |
|---|---:|---:|
| Prior weight | 0.50 | 0.50 |
| Residual in cm | 1.20 | 0 |
| Residual variance in cm² | 0.18 | 0.18 |
| Squared residual divided by its variance | 8 | 0 |
| Likelihood relative to the better prediction | $\exp(-4)$ | 1 |
| Posterior weight | 1.80% | 98.20% |
| Updated position in cm | 0 | +0.60 |

The likelihoods have equal width, so their common normalization cancels. The second weight becomes $1/(1+\exp(-4))=0.9820$. Both gains are one half. Combining the **updated** positions with the **updated** weights gives $0.0180\times 0+0.9820\times 0.60=0.589$ cm. This is how a later hit can resolve an earlier ambiguity in the material path.

## 3. How the plug creates components

### 3.1 The five quantities that describe a track

NA6PRoot uses $z$ along the beam, $x$ in the bending plane and $y$ in the non-bending direction. Detector planes are perpendicular to $z$. The muon travels with positive longitudinal momentum $p_z$. At a specified $z$, the **state vector** $\mathbf x$ is a column of five numbers,

$$
\mathbf x=(x,y,t_x,t_y,\kappa)^T,\qquad
p_{XZ}=\sqrt{p_x^2+p_z^2},\quad
t_x=\frac{p_x}{p_{XZ}},\quad t_y=\frac{p_y}{p_{XZ}},\quad
\kappa=\frac{q}{p_{XZ}}.
$$

| Quantity | Meaning and units |
|---|---|
| $x,y,z$ | Position coordinates in cm |
| $p_x,p_y,p_z$ | Momentum components in GeV/$c$, where $c$ is the speed of light |
| $p_{XZ}$ | Magnitude of the momentum projected onto the $x,z$ plane, in GeV/$c$ |
| $t_x,t_y$ | Dimensionless direction parameters with the same denominator $p_{XZ}$ |
| $q$ | Charge in units of the positive elementary charge, +1 or −1 for a muon |
| $\kappa$ | Signed inverse projected momentum in $(\mathrm{GeV}/c)^{-1}$, which controls bending in a given field |

A superscript $T$ transposes a column into a row or interchanges the rows and columns of a matrix. Bold quantities denote vectors. Each component stores a mean state $\boldsymbol\mu$ and a **covariance matrix** $C$. Its diagonal entry $C_{kk}$ is the variance of state coordinate $k$. An off-diagonal entry $C_{kl}$ measures how errors in coordinates $k$ and $l$ vary together. For example, an uncertain direction can make the extrapolated position uncertain. The code stores the 15 distinct entries of this symmetric five-by-five matrix.

### 3.2 Predicting which side of an edge the track occupies

The absorber is divided into slices along $z$. At the downstream face of a slice, use the local direction to estimate the radius halfway through it. Let $\Delta z$ be the signed displacement to the midpoint, negative for inward propagation. Write $c_z=p_z/p_{XZ}=\sqrt{1-t_x^2}$. Evaluating the state coordinates at their component means gives the midpoint estimate $(X,Y)$ and radius $r$,

$$
X=x+\Delta z\,t_x/c_z,\qquad
Y=y+\Delta z\,t_y/c_z,\qquad
r=\sqrt{X^2+Y^2}.
$$

This short straight projection decides whether to split. Each resulting component subsequently travels through the field and the actual material geometry using the standard propagator.

For small changes in the state, the **gradient** $\mathbf h$ tells us how much the projected radius changes per unit change in each coordinate. Differentiating the preceding equations gives

$$
\mathbf h=\frac{1}{r}
\left(X,\ Y,\ \frac{\Delta z(X+Yt_xt_y)}{c_z^3},\ \frac{\Delta zY}{c_z},\ 0\right)^T.
$$

Let $R$ be the radius of the boundary being considered. The radial uncertainty $\sigma_r$ and the signed distance $d$ in units of that uncertainty are

$$
\sigma_r^2=\mathbf h^T C\mathbf h,\qquad d=\frac{r-R}{\sigma_r}.
$$

For example, a track predicted 0.50 cm outside the edge with $\sigma_r=0.50$ cm has $d=1$. The probability of a smaller radius than $R$ is still about 16%. A distance in centimetres alone cannot convey that probability.

### 3.3 Dividing the probability and updating the state

Let $\phi(u)=\exp(-u^2/2)/\sqrt{2\pi}$ be the density of a standard Gaussian with zero mean and unit variance. Its cumulative probability $\Phi(a)=\int_{-\infty}^{a}\phi(u)\,du$ is the area below the dimensionless limit $a$. The locally linear prediction puts probabilities $P_{<}=\Phi(-d)$ and $P_{>}=\Phi(d)$ on the smaller and larger radius sides of $R$. For a parent weight $w$, the child weights are $wP_{<}$ and $wP_{>}$. At the outer edge the smaller radius points toward the plug. At the edge of a central hole it points into the hole.

Conditioning means keeping only the portion of the distribution on the chosen side. To calculate its mean, standardize the radial fluctuation to a variable $U$ with unit variance. The dividing point is $U=-d$. Since the derivative of $\phi(u)$ is $-u\phi(u)$, integrating $u\phi(u)$ on each side and dividing by the side probability gives the two conditional means $\lambda_{<}$ and $\lambda_{>}$,

$$
\lambda_{<}=-\phi(d)/P_{<},\qquad
\lambda_{>}=\phi(d)/P_{>}.
$$

For either choice $\lambda$, integrating $u^2\phi(u)$ on the same side gives a conditional second moment $1-d\lambda$. Subtracting the squared mean gives variance $1-\lambda(\lambda+d)$. At the edge, $d=0$ and the two means are $\pm\sqrt{2/\pi}$, as in the worked example in Section 2.3.

The vector $\mathbf v=C\mathbf h/\sigma_r$ is the covariance of each state coordinate with $U$. The part of the state that varies with $U$ is $\mathbf v U$. The remaining covariance is $C-\mathbf v\mathbf v^T$. Substituting the conditional mean and variance of $U$ therefore gives the child mean and covariance at the slice entrance,

$$
\boldsymbol\mu'=\boldsymbol\mu+\lambda\mathbf v,\qquad
C'=C-\lambda(\lambda+d)\mathbf v\mathbf v^T.
$$

The matrix $\mathbf v\mathbf v^T$ contains all pairwise products of entries of $\mathbf v$. Even though the straight projection has zero direct derivative with respect to $\kappa$, correlations in $C$ can change its estimate. Each clipped distribution is approximated by a Gaussian with these two moments. Before material transport, recombining both children recovers the parent's original mean and covariance.

## 4. Transport, matching and refitting in NA6PRoot

### 4.1 Following each path through material

For each component, let $f$ denote the transport from one plane to the next. It includes bending in the magnetic field (expressed in kGauss) and the mean energy correction for the traversed material. Let $F$ be the matrix of first derivatives of $f$ with respect to the input state. It describes how small input errors affect the prediction. The matrix $Q$ adds uncertainty from random processes in the material. The usual first-order prediction, denoted by a superscript minus, is

$$
\boldsymbol\mu^-=f(\boldsymbol\mu),\qquad C^-=FCF^T+Q.
$$

NA6PRoot evaluates the material along each component's trajectory using the ROOT geometry navigator. A path through more tungsten can require a larger energy correction and acquire more directional uncertainty. The resulting components can differ in position, direction, inverse momentum and precision.

The algorithm reads the slice dimensions and materials from the detector layout. It tries the outer edge first and then, if needed, the inner edge. It makes at most one split per component per slice. The default rule considers edges within three radial standard deviations and requires each child to carry at least 0.005 of the total probability. Otherwise the parent continues intact. The downstream muon wall is excluded from splitting.

### 4.2 Keeping the calculation finite

If every component split in every slice, the number of paths would double each time. The implementation uses space for eight temporary children and retains at most four components after each slice. When necessary it merges the closest pair, comparing squared coordinate differences divided by the summed variances of the two components and weighting the distance by the pair's weights. The full covariance enters the merge.

For a group of components with total weight $W=\sum_i w_i$, define the within-group fractions $\alpha_i=w_i/W$. The merged component has weight $W$, mean $\bar{\boldsymbol\mu}$ and covariance $\bar C$,

$$
\bar{\boldsymbol\mu}=\sum_i\alpha_i\boldsymbol\mu_i,\qquad
\bar C=\sum_i\alpha_i\left[C_i+
(\boldsymbol\mu_i-\bar{\boldsymbol\mu})(\boldsymbol\mu_i-\bar{\boldsymbol\mu})^T\right].
$$

The first term measures spread within each prediction. The second measures the separation of their centres. In the worked example in Section 2.3 these contributions to the horizontal variance are $0.30^2$ and $0.60^2$ cm², giving $0.45$ cm². The merge preserves the mean and covariance but loses the two peaks. Removing low-weight components, called **pruning**, can also change the mean and covariance.

### 4.3 Comparing an MS prediction with a VT track

The matching stage starts from the fitted MS1 state and propagates inward to a common comparison plane. A VT track is eligible for detailed comparison if it passes the preliminary checks for at least one component. The algorithm then scores the pair once using all available components.

Let $\boldsymbol\nu$ and $V$ be the mean state and covariance of the VT track at this plane. For MS component $i$, let $\boldsymbol\mu_i$ and $C_i$ be the propagated mean and covariance. Assuming independent measurement errors, the residual $\boldsymbol\delta_i$, its covariance $S_i$, and its squared distance $D_i^2$ in uncertainty units are

$$
\boldsymbol\delta_i=\boldsymbol\nu-\boldsymbol\mu_i,\qquad
S_i=C_i+V,\qquad
D_i^2=\boldsymbol\delta_i^T S_i^{-1}\boldsymbol\delta_i.
$$

The inverse matrix $S_i^{-1}$ accounts for both precision and correlations. In one dimension this expression is the squared residual divided by its variance, as in the example. The determinant $\det S_i$ measures the squared scale of the uncertainty volume. A broader prediction places less probability density near its centre.

The plug model sums the weighted densities to obtain $L$, dropping a common Gaussian constant. It computes a reference $B$ by setting each residual to zero while retaining the same covariances. The dimensionless matching score is $A$,

$$
L=\sum_i\frac{w_i\exp(-D_i^2/2)}{\sqrt{\det S_i}},\qquad
B=\sum_i\frac{w_i}{\sqrt{\det S_i}},\qquad
A=-2\ln(L/B).
$$

Here $\ln$ is the natural logarithm. A smaller score indicates better agreement. With one component $L/B=\exp(-D_1^2/2)$ and the score is the familiar KF squared distance. With several components the reference is an upper bound, since distinct predictions cannot all coincide with a single VT track. The score generally has no simple chi-square distribution. A **cut** is the upper threshold applied to this score. Raising it admits less compatible candidates. The code evaluates the densities using matrix factorization and logarithms to avoid numerical loss for small probabilities.

### 4.4 Updating with individual hits

After matching, the inward refit starts afresh at MS4, processes the MS measurements, builds the material hypotheses again and then processes VT hits from VT5 inward. Restarting prevents the VT track used for selection from also entering as an extra measurement alongside its own hits.

For a hit with measured two-dimensional position $\mathbf a$ and measurement covariance $D$, let $H$ select the first two coordinates of the predicted state. The hit residual $\mathbf e_i$ and its covariance $U_i$ are

$$
\mathbf e_i=\mathbf a-H\boldsymbol\mu_i^-,\qquad
U_i=HC_i^-H^T+D.
$$

The matrix gain $K_i$ transfers the position correction to all correlated coordinates. A superscript plus denotes the state after the hit,

$$
K_i=C_i^-H^TU_i^{-1},\qquad
\boldsymbol\mu_i^+=\boldsymbol\mu_i^-+K_i\mathbf e_i,\qquad
C_i^+=C_i^{-}-K_iU_iK_i^T.
$$

The weight update of Section 2 uses the hit likelihood proportional to $\exp(-\mathbf e_i^TU_i^{-1}\mathbf e_i/2)/\sqrt{\det U_i}$. Components that fail propagation, the hit compatibility limit or the state validity checks are discarded. The fitter removes negligible posterior weights and rescales the surviving weights to sum to one. If none survive, the fit fails. After the last hit it merges the survivors into one output track using Section 4.2. The refit quality sums the squared hit distances averaged with the final weights. This quantity serves a different purpose from the track matching score $A$.

### 4.5 What the comparisons isolate

| Model | Treatment of material uncertainty |
|---|---|
| Conventional KF | Follows one trajectory with the standard mean material correction and random spread. |
| Energy-loss GSF | Uses a calibrated mixture of energy corrections selected by momentum. The two-component study uses two possible loss distributions. Its score uses the MS covariance alone in the reference $B$, so its numerical cut has a different interpretation. |
| Extra inverse-momentum variance | Follows the nominal trajectory and adds the estimated variance from different accumulated energy corrections to the uncertainty of $\kappa$. |
| Merged plug GSF | Propagates separate paths, then replaces them by one Gaussian at the matching plane and again before the first VT update in the separate refit. |
| Full plug GSF | Retains the material alternatives for matching and for successive VT hit updates, subject to the component limit. |

The full plug model uses the standard material corrections on each path. The energy-loss mixture is a separate comparison. Only the offline evaluation uses the identity of the simulated particles.

# Part II · NA6PRoot simulation study

## 5. What the study measures

A **thermal dimuon** is a pair of oppositely charged muons generated here from a virtual photon emitted by hot matter. Embedding adds the pair's simulated detector signals to a lead–lead collision background at the same production point. Each event contains one generated thermal pair. We evaluate each daughter separately, then form every distinct pair of accepted tracks with opposite reconstructed charges in the same event. One track can enter several pairs. We apply no invariant-mass selection.

The reconstruction requires five VT hits and four MS hits, runs inward only and excludes clusters from the muon identification detector (MID). A simulated **truth label** identifies the particle associated with a track. A clean label is valid and carries no fake flag.

**Fake means any accepted candidate outside the thermal signal.** Even a perfectly reconstructed background muon counts as fake. This definition measures contamination of the selected sample, including both physical background and reconstruction errors.

| Count | Single muon | Dimuon |
|---|---|---|
| Generated $N_g$ | All generated thermal daughters | All generated thermal pairs |
| Eligible $N_e$ | Daughter with clean standalone VT and MS tracks passing the hit requirements before matching | Both daughters eligible |
| Signal $N_c$ | Accepted track with clean, equal VT and MS labels identifying a thermal daughter | Opposite-sign pair of two signal tracks identifying the two distinct daughters of the same thermal pair |
| Fake $N_f$ | All remaining accepted tracks | All remaining opposite-sign pairs, including combinations of one signal and one background track |

$$
\text{Conditional efficiency}=\frac{N_c}{N_e},\qquad
\text{Generated efficiency}=\frac{N_c}{N_g},\qquad
\text{Purity}=\frac{N_c}{N_c+N_f},\qquad
\text{Fake fraction}=\frac{N_f}{N_c+N_f}.
$$

The formulas apply separately to tracks and pairs. **Efficiency** in the tables is conditional on eligibility. Purity and fake fraction use all accepted candidates and sum to 100%. Each event can contribute at most one true thermal pair but many background combinations. Pair purity therefore depends on the number of embedded signal pairs per collision. We count the pairs directly, since both daughters share the same background.

## 6. Results

### 6.1 Common matching threshold

All methods use the default matching cut of **15** (`mtMaxChi2Match=15`). Only the matching threshold was standardized. We kept the study’s five VT hits, four MS hits, preliminary selection and refit limits. A common threshold makes the configuration easy to compare, although the score distributions described in Section 4 differ between methods.

### 6.2 Original comparison and controls

The original evaluation contains 100,000 generated thermal muons in 50,000 pairs. Of these, 7,062 muons and 462 pairs were eligible. These backgrounds had been studied previously. We used them to compare the models and repeated the main comparison on separate events in Section 6.3.

| Method | Muon eff. | Muon purity | Muon fake | Pair eff. | Pair purity | Pair fake |
|---|---:|---:|---:|---:|---:|---:|
| KF | 89.17% | 23.09% | 76.91% | 77.92% | 8.63% | 91.37% |
| Energy-loss GSF | 89.01% | 22.83% | 77.17% | 77.71% | 8.32% | 91.68% |
| Extra inverse-momentum variance | 89.92% | 21.86% | 78.14% | 79.87% | 7.81% | 92.19% |
| Merged plug GSF | 92.34% | 21.74% | 78.26% | 83.98% | 7.67% | 92.33% |
| Full plug GSF | 91.35% | 27.12% | 72.88% | 82.68% | 11.90% | 88.10% |

Relative to the KF, the full plug GSF recovered 154 additional signal muons and 22 additional signal pairs. It removed 3,636 non-signal tracks and 982 non-signal pairs. The merged version recovered six more signal pairs than the full version, with 1,841 more non-signal pairs.

Of 1,121 eligible muons estimated to cross a tungsten boundary, the KF recovered 831 and the full plug GSF recovered 904. This diagnostic uses a straight line between the estimated absorber entry and exit points. Section 6.3 groups tracks by penetration depth instead.

With splitting suppressed by a negligible boundary window, the plug calculation gave 6,298 signal muons and 360 signal pairs, within one signal muon of the KF result.

### 6.3 Independent validation by tungsten plug region

We generated 100 new Pb–Pb backgrounds at 40 GeV per nucleon and embedded 500 independent thermal dimuons at each background vertex. The resulting 50,000 events contain 100,000 generated signal muons. Background seeds were 3921601 through 3921700. Signal seeds were 8235200 + 500 times the zero-based background index. The analysis used the same three methods throughout. We reprocessed the saved tracks at the common default threshold after the earlier comparison of several cuts. All methods shared the reconstructed VT and MS tracks. The fit required five VT and four MS hits, ran inward only and excluded MID clusters.

We estimated the incident muon's path from simulated VT5 and MS1 hits propagated to the front absorber faces. For every tungsten slice we evaluated the straight chord between those faces over the slice's longitudinal extent. Let $r$ be the chord radius at the position being examined and $R_{out}$ the outer plug radius. For a solid cylinder the signed clearance is $r-R_{out}$. For an annulus with hole radius $R_{in}$ it is $\max(r-R_{out},R_{in}-r)$. The minimum over all slices defines the deepest penetration. **Far** means at least 1 cm outside, **inside** means at least 1 cm into tungsten, and **border** covers the intervening band. A trajectory crossing an edge can therefore belong to the inside group. These categories differ from the earlier crossing diagnostic. They estimate material exposure and carry uncertainty from the chord approximation. Each candidate uses the path of its MS particle regardless of the assigned VT partner. For background particles the same muon propagation approximation is used. A pair takes the region of the daughter with the deeper penetration. Both tracks must be far for a pair to be far. Either track inside places the pair inside. The remaining classified pairs belong to the border. An unreliable MS label or missing path leaves the track and every pair containing it unclassified.

The eligible counts were 5,012 muons and 203 pairs far from the plug, 1,768 muons and 208 pairs at the border, and 373 muons and 73 pairs inside. Altogether 7,153 muons and 484 pairs were eligible.

| Region | Method | Muon eff. | Muon purity | Muon fake | Pair eff. | Pair purity | Pair fake |
|---|---|---:|---:|---:|---:|---:|---:|
| **Far** | KF | 94.21% | 36.61% | 63.39% | 86.21% | 15.01% | 84.99% |
|  | Energy-loss GSF | 93.93% | 35.29% | 64.71% | 83.74% | 15.78% | 84.22% |
|  | Full plug GSF | 94.41% | 38.17% | 61.83% | 86.21% | 15.64% | 84.36% |
| **Border** | KF | 83.03% | 41.61% | 58.39% | 75.48% | 25.99% | 74.01% |
|  | Energy-loss GSF | 82.35% | 41.07% | 58.93% | 75.96% | 25.32% | 74.68% |
|  | Full plug GSF | 87.78% | 48.18% | 51.82% | 82.69% | 32.70% | 67.30% |
| **Inside** | KF | 72.92% | 18.80% | 81.20% | 67.12% | 13.96% | 86.04% |
|  | Energy-loss GSF | 69.97% | 19.57% | 80.43% | 68.49% | 15.87% | 84.13% |
|  | Full plug GSF | 72.12% | 22.09% | 77.91% | 71.23% | 19.55% | 80.45% |
| **All** | KF | 90.34% | 21.72% | 78.28% | 78.72% | 8.40% | 91.60% |
|  | Energy-loss GSF | 89.82% | 20.81% | 79.19% | 78.10% | 7.55% | 92.45% |
|  | Full plug GSF | 91.61% | 24.17% | 75.83% | 82.44% | 11.22% | 88.78% |

Every eligible signal had a usable path. The overall rows also include the following non-signal candidates with unknown region. Regional purities describe candidates with identifiable paths.

| Method | Unclassified tracks | Unclassified pairs |
|---|---:|---:|
| KF | 11,878 | 2,415 |
| Energy-loss GSF | 12,650 | 2,988 |
| Full plug GSF | 10,279 | 1,646 |

For example, the full plug GSF recovered 399 of 484 eligible thermal pairs (82.44% conditional efficiency), or 399 of 50,000 generated pairs (0.798% generated efficiency). Of 3,557 accepted opposite-sign pairs, 399 were signal (11.22% purity) and 3,158 were background (88.78% fake fraction).

We resampled the 100 backgrounds with replacement 10,000 times, keeping each background’s 500 events together across methods. The central 95% of the differences give a paired bootstrap interval for each comparison. Differences in percentages are expressed in percentage points.

The full plug GSF recovered 91 more signal tracks and accepted 2,729 fewer non-signal tracks than KF. Conditional efficiency increased by 1.27 points (95% interval 0.72 to 1.82) and purity by 2.45 points (0.77 to 4.54).

The full plug GSF recovered 18 more signal pairs and accepted 997 fewer non-signal pairs than KF. Pair efficiency increased by 3.72 points (1.04 to 6.37) and purity by 2.82 points (0.93 to 7.00). The border contributed 15 of the 18 additional signal pairs. Of the 997 fewer non-signal pairs, 769 came from the unclassified group.

The [single-muon counts](MuonGSF-validation.csv) and [pair counts](MuonGSF-pairs.csv) retain the observations by background. With NA6PRoot loaded and the thermal input histogram in the repository data directory, run `bash test/embedding/plug/run.sh /path/to/new-directory 24` to regenerate the study. The last argument controls concurrency.

## 7. Computational cost

Over the original 100,000 events including tuning and evaluation, summed processor (CPU) time for matching was 289 s for the KF and 320 s for the full plug GSF, including event input and output. This corresponds to about 11% more CPU time for matching in this run. The cost depends on how often tracks approach a boundary and how many components survive.

## 8. Limitations and discussion

The split uses a local linear radial projection at the slice midpoint. The approximation can be weak near the beam axis, where radial direction is poorly defined, and for trajectories whose curvature changes substantially within a slice. Only one boundary is considered per slice and the outer edge is tried first. Component pruning and merging further approximate the true non-Gaussian path distribution. These choices keep the implementation bounded and fast, though they can miss combinations of multiple boundary crossings within one slice.

The independent sample covers 100 new backgrounds in one geometry. Only 73 eligible pairs fall inside the plug. The region estimates rely on simulated paths and omit unclassified backgrounds from the three regional groups. Overall results include those backgrounds. The study does not assess mass resolution.

## 9. Conclusion

At a matching threshold of 15, the plug GSF improved both conditional efficiency and signal purity for single muons and opposite-sign pairs. The largest gain in signal yield came from the border. Even with this improvement, nearly nine in ten accepted pairs were outside the thermal signal in this embedding sample.
