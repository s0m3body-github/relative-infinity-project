# Operational Expansion and Binding in a Reversible Field Universe

Experimental draft III · 24 December 2026 · [Paper I](extended_clocks.md) · [Paper II](reciprocal_geometry.md) · [Predictions and withheld speeds](turning_forecast.md) · [Reproduction and exceptions](runs.md#reconstructing-the-force-from-first-turns)

**Question.** How much of the surrounding field must an observer keep to predict a pair's motion? In a one-dimensional ring we can predict the first maximum separation of a rolling pair very closely from neighbouring speeds. The same data predict every one of ten new higher-speed turns too early. Measurements on the two legs of a single orbit also conflict with a conservative description using this separation alone.

The underlying model has two independently conserved matter components, a reciprocal binding field h and an environmental field b. A and B label the .60 and .85 clocks. In the static runs b stays zero. In the prescribed rolling control b evolves homogeneously. In the light AB preparation matter and h also source the rolling b field at the earlier weak load. Each object starts with a specified outward speed v. We distinguish the unwrapped separation of the two charge centres, the separation of two readable local phase marks, a simultaneous physical length computed using an assumed background and the elapsed phase for an actual signal path. These observables require different information. See [field equations](dynamical_scale.md), [launch rules](ring_escape.md) and [instrument controls](crossed_findings.md).

## 1. Predicting an unseen turn

**Proposition.** Suppose a Newtonian relative coordinate r has a fixed potential U, constant positive inertias and a single increasing branch of turning energies. Let \(d=r(0)\), \(m_r=M_1M_2/(M_1+M_2)\) and \(\dot r(0)=2v\). In the absence of external work or exchange with other degrees of freedom,
\[
 W(r)=\frac{U(r)-U(d)}{2m_r},\qquad \frac{\dot r^2}{4}+W(r)=v^2.
\]
For equal masses \(2m_r=M\). Put \(f=W^{-1}\) and \(s=v^2\). For absolutely continuous f with finite integrals, turning distance and time determine one another by
\[
 T(v)=\frac12\int_0^s\frac{f'(p)}{\sqrt{s-p}}\,dp
 =\int_0^v f'(v^2-y^2)\,dy,\qquad
 f(s)=d+\frac{2}{\pi}\int_0^s\frac{T(\sqrt p)}{\sqrt{s-p}}\,dp .
\]

*Proof.* Integrate the positive-speed leg, substituting \(p=W(r)\), then \(p=s-y^2\). For the inverse substitute the first formula into the last integral and exchange integration order. The inner integral from q to s of \([(p-q)(s-p)]^{-1/2}\) is \(\pi\) by \(p=q+(s-q)\sin^2\theta\). Integrating \(f'\) gives the result. The launch value fixes the additive constant. This is an Abel inversion. A finite list of turns does not fix a unique interpolation.

**Experiment.** The [archive](turn_archive_results.json) was already complete when the [forecast](turning_forecast.md) was written. Nine packets had been seen. The archival analysis used alternating ranks and indicated a timing problem. The [new trials](turn_pairs.md) used a fixed split before running them. At d=20 we trained on peaks at zero and .005 intervals through .030, then .002 intervals through .050 for light AB. We reserved every midpoint. We fitted a monotone cubic to peak separation against squared speed, with straight segments as a control. Each prediction uses only the training distances, the initial gap and the requested speed. The time integral is exact for each interpolant up to roundoff by [piecewise quadrature](turn_archive.md).

![Errors in predicted turning times for the two choices of interpolation](turn_validation.svg)

On the 192-unit ring at 32 cells per unit, the six lower-speed light AB trials had peak errors at most .00188 and timing errors at most 2.23%. At the ten speeds from .031 to .049, the worst peak error was .019081, yet the cubic predictions were **7.80% to 12.75% early** relative to the measured times. Both interpolants predicted all ten too early on each of the three grids. At v=.043, the observed peak was 38.27265 and the prediction exceeded it by only .001515. The predicted time was 530.245 and the observed time 607.739. For the separate local phase mark the corresponding times were 530.244 and 606.945. At .047 the charge-centre peak missed by less than .000020 and the time by 63.19.

The reverse test was added after the forward results. Interpolating only training times against v, starting at zero, predicted **larger** peaks at all ten withheld high speeds on each grid. On the finest grid the errors were +.1893 to +2.7260. These directions use the same underlying data. They are complementary diagnostics. For static AA and AB on the lower-speed split, the worst cubic timing errors were 6.32% and 3.46%. Sparse training can matter even for static matter. The high-speed extension was specific to light AB. [Raw test and training lists](turn_pairs_results.json) · [Reverse calculation and signed errors](turn_review_results.json)

## 2. A test independent of interpolation between launches

A time-independent potential predicts \(\mathcal H(r)=(\dot r_{\rm out}^2-\dot r_{\rm in}^2)/4=0\). This equality also holds for a position-dependent positive mass if the same conserved energy determines a unique absolute speed at each r. More generally, replacing r by a fixed smooth invertible coordinate with nonzero derivative multiplies \(\mathcal H\) by the square of that derivative at the crossing. Such a change cannot explain away a nonzero sign. A time-dependent conversion to physical separation can change it.

At v=.050, L=192 and 32 cells per unit, the first maximum was 47.942942 at 696.71335. Return through exactly 20 was at 1372.78304, **20.64366 earlier** than the time-symmetric prediction. The old 1373.50 stop used 19.95. At 33.97147 the two signed relative speeds were +.0569624 and −.0634447. This gives \(\mathcal H=-.000195127\). The ratio \(\mathcal H/v^2\) went from −.05284 to −.07372 to −.07805 at 8, 16 and 32 cells per unit. Doubling the differencing half-window changed the normalized result by about .00061. The separate local mark gave −.07308. At .043 the two detectors gave −.04746 and −.04745.

The half-excursion sign changes with launch speed. At .030 the ratio was +.24694 for light AB, −.00342 for static AA and +.00159 for static AB on the finest large ring. A single friction sign would be hard to infer from these data. Differences between discretizations, field memory, background evolution, travelling radiation and the definition of the bodies all require attention. Reversibility of the full fields only predicts retracing when **all** relevant momenta and internal states are reversed appropriately. The comparison here follows an unmodified trajectory through a spatial turning point.

Eight rolling controls without b feedback failed a drift or path gate at .0275 or .030 on the coarser grids. Preserve their [records](turn_pairs_results.json) and each separately lost phase mark. These discrepancies constrain the reduction at the tested resolution. They provide no proof of dissipation or of a continuum lower bound.

## 3. Comparing two inferences of an exponential range

For \(U=-A e^{-\mu r}\), put \(v_e^2=Ae^{-\mu d}/(2m_r)\). At a turn an excursion x satisfies \(v^2=v_e^2(1-e^{-\mu x})\). Integrating the outbound leg gives
\[
 T=\frac{\sqrt{e^{\mu x}-1}}{\mu v}
       \arctan\sqrt{e^{\mu x}-1}.
\]
The short and long trials are comparable after selecting the same L=192, light AB, d=20, charge detector and n=32. Their initial boosts differ as required. The matched short maximum at .010 was 20.343992. We used the archived quarter-step times for these two retrospective inferences.

| Inputs | Inferred inverse range | Independent consequence | Observed |
|---|---:|---|---|
| .050 turn time and maximum | .0416414 | .010 maximum 20.66978 | 20.34399 |
| Same long turn | .0416414 | first 40 crossing at 298.115 | 314.75 |
| Two maxima | .1136117 | .050 turn at 1150.24 | 696.75 |

The long fit gives an apparent range 24.0146 and formal escape speed .0602963. The inconsistent predictions preclude treating either fitted inverse range as a measurement of a common fixed exponential law at this accuracy. The microscopic h scale was fixed independently. [Archived fits](turn_archive_results.json)

## 4. Limits on escape claims

With \(\delta=1-v^2/v_e^2\downarrow0\) the line solution gives \(x=-\ln\delta/\mu\) and
\[
 T=\frac{\arctan\sqrt{(1-\delta)/\delta}}{\mu v_e\sqrt{\delta}}
 \sim\frac{\pi}{2\mu v_e\sqrt{\delta}}.
\]
Thus any finite time cutoff misses some returns in this idealization. A smooth ring barrier has a different local law. If \(W=W_*-\kappa z^2/2+O(z^3)\) at distance z from a nondegenerate maximum, the leading travel integral for \(v^2=W_*-\epsilon\) contains \(\operatorname{arcosh}(z\sqrt{\kappa/(2\epsilon)})/\sqrt{2\kappa}\). The delay is logarithmic. A first hit of 40 does not test either asymptotic law.

For static AA the [isolated tail and inertia](excursion_limit.md) give \(M=2.14073,\ H=.160912,\ \sqrt{A/M}=.401585,\ \mu=.25\) without using any pair turns. The periodic-image threshold for reaching 40 is inside all eight gap-by-length brackets. At d=20 both rings give [.0326886,.0328529]. On L=192 the ratios to that threshold are as follows.

| Initial gap | Measured ratio interval | Line to 40 | Line to infinity |
|---:|---:|---:|---:|
| 22 | .77320–.78099 | .77709 | .77880 |
| 24 | .59997–.60602 | .60299 | .60653 |
| 28 | .35802–.36163 | .35982 | .36788 |

The grid itself includes the line prediction. Its upper endpoints limit the precision of this comparison. Keep the two exact floating-point comparisons just outside the endpoints for the direct line at L=192, gaps 22 and 28. For rolling AB the radius brackets move from [.038,.040] to [.042,.044] to [.044,.046] as L grows from 96 to 144 to 192. In 24 records, counting mesh repeats, the pair came back after crossing 40. [Extended study](excursion_limit_results.json)

## 5. Launching the same physical pair at four epochs

For the prescribed source-free expanding solution \(a(\tau)=\sqrt{1+\Omega^2\tau^2}\), with \(\Omega^2=2\Lambda\), differentiation gives \(H=\Omega^2\tau/a^2\) and \(\ddot a/a=\Omega^2/a^4\). The [conditional slow-motion calculation](epoch_pair.md) yields \(\ddot R=(\ddot a/a)R-2U_R/M\) for the physical separation of equal masses. It assumes a fixed physical interaction. We separately evolved the matter and reciprocal h on the homogeneous background. R uses the known homogeneous slice. The observer's radar measurement is a separate experiment.

At physical gap 20 and initial physical separation rate .04, the finest 192-unit runs give the following results. The approximate return prediction uses the isolated tail calibration above. Return means below 19.95 in elapsed homogeneous proper time.

| Launch scale | Maximum R | Return | Predicted return | Return if each peculiar speed stays .020 |
|---:|---:|---:|---:|---:|
| 1 | 23.5743 | 419.90 | 415.50 | 419.90 |
| 2 | 21.8801 | 205.56 | 205.25 | unseen by 576 |
| 4 | 21.8440 | 201.31 | 200.75 | 376.27 |
| 8 | 21.8439 | 201.27 | 200.50 | 270.15 |

The later launches are easier to restore at fixed initial physical rate in these examples. Holding the peculiar speed instead adds \(20H_i\) to the initial rate. At scale 2 this gives .06255. The coordinate gap fell below 19.95 while the physical gap was still 30.65 and rising near the end. Matching the clock profiles alone does not match the initial physical motion. These [epoch tests](epoch_pair_results.json) concern first excursions. Neither indefinite binding nor autonomous generation of this background follows.

## 6. What a distant clock records

[Eight-station protocol](reference_array.md)

Place eight additional freely evolving material stations around the ring. Repeat with .60, .85 and 1.2987749538375275. In each trial all stations use the same composition. Give each a zero, .0001 or .001 weight in the field source and energy. These weights are model controls. The probes start with bare profiles in the local field and no prepared self-field. The full [station records](reference_array_results.json) include both circuits, reflected signals, reception frequency, crossed order and the local fields. All five original checks passed. Of the individual station records, 1,139 lasted to the horizon and 157 ended at the speed gate. We retain only completed paths up to failure.

For the comparison require the same station identity, valid initial and final laps in both senses and a minimum clearance of 12 from both pair centres through reception, on all three grids, at all three weights and for all compositions. This selection uses simulation coordinates. A station alone cannot make that selection. No retained run failed the charge or energy check where applicable. Compare each direction to its own send-zero duration in that station's material ticks. The table gives the range of the two-direction average fractional change over the common far sites and clock types, at send 576, passive source weight and 32 cells per unit.

| Pair and environment | L | Common stations | Change in mean circuit duration |
|---|---:|---|---:|
| Static AA, d=20, v=0 | 96 | 0, 1 | −.0027% to +.0061% |
| Static AA, d=20, v=.015 | 192 | 0, 1, 2, 6, 7 | −.0112% to +.0215% |
| Static AA, d=22, v=.005 | 192 | 0, 1, 2, 6, 7 | −.0110% to +.0221% |
| Prescribed rolling AB, d=20, v=.01 | 96 | 0, 1 | +161.67% to +162.39% |
| Light reciprocal AB, d=20, v=.01 | 96 | 0, 1 | +96.66% to +96.90% |
| Light reciprocal AB, d=20, v=.01 | 192 | 0, 1, 2, 6, 7 | +140.52% to +141.54% |

The earlier positive growth in three static controls was measured with a moving member of the pair and a different return path. Distant circuits show little net change there. In the 96-unit light run the **same two** distant stations give +9.01% to +9.02%, +28.77% to +28.84%, +58.75% to +58.88% and +96.66% to +96.90% at sends 144, 288, 432 and 576. These are four increasing samples. They do not prove monotonicity between samples. Station IDs also matter for the controls. Stations 0 and 1 cover a limited part of the small ring.

For the 96-unit light case, the largest final difference between compositions at one site is .238 percentage points, below the largest 16-to-32 grid change of .780 points. Shifting the probe weight from zero to .0001 or .001 changes the finest average by at most .033 or .323 points respectively. At L=192 the corresponding composition and grid spreads are .603 and 1.704 points. The signs and large size of these changes survive the checks. The size of an intrinsic composition effect is unresolved. The [common-site comparison](reference_compare_results.json) retains all the masks, direction differences and controls.

### Which part of the measurement changed?

For one direction define the instrument's mean rate over the lap by \(\bar F_s=\Delta\tau_s/\Delta t_s\). In the simulation coordinate time,
\[
 \frac{\Delta\tau_s}{\Delta\tau_0}
 =\frac{\Delta t_s}{\Delta t_0}\frac{\bar F_s}{\bar F_0}.
\]
This decomposition uses additional information unavailable from the emitting clock alone. For light AB at L=96, the final coordinate lap duration changed by −.90% to +.93% across the two directions and far stations. Mean material rates grew by **96.53% to 96.99%**. The separately integrated fixed-site \(e^b\) rate predicts +96.664% to +96.666% circuit growth. The instantaneous one-unit rate at send 576 had grown by only 84.65% to 85.74%. Integrating over the actual trip is essential. On L=192 the coordinate range is −2.30% to +2.45% and mean rates grow by 139.18% to 142.05%. A unit-speed signal on a fixed ring and changing material standards can account for the distant operational effect. These data do not establish growth of the underlying coordinate ring.

**Counterexample for the new instrument.** In the resting static control on L=96 even the distant neighbour echo from station 0 to 1 grows by 24.97% to 26.62%, although the mean laps are nearly constant. In the rolling light case that neighbour echo grows by 173.56% to 175.66%. Free reference bodies move relative to one another. There is no common far opposite pair on this ring. At L=192 the light-case opposite echoes in one direction range from +95.62% to +193.58%. These paths cannot be substituted for an average circuit, and averaging two directions does not remove all changes in trajectory. [Directed paths, fixed-site histories and factors](reference_links_results.json)

## 7. Scope of the evidence

Six earlier local passages survived an unwrapping check. The new data show broadly shared growth on distant circuits for the same initial conditions with passive probes. We have no demonstration of permanent binding, a unique physical geometry, matter causing the expansion, or observational GR/SR parity. The rolling potential already changes the large-scale rate with its matter source switched off. Finite ring size changes the feedback and the time sampled by each path.

The [checkpoint and moving-boundary follow-up](runs.md#reversals-energy-and-independent-clock-forecasts) now compares partial reversals, signed fluxes and timing on withheld launches. The [six flagged controls](runs.md#first-issue-to-resolve) and residuals larger than the apparent kinetic gain leave the source of the transfer open. The [station comparison](runs.md#independent-signal-forecasts) tests the fixed-path prediction separately from motion inferred using measured arrivals.
