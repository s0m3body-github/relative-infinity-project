# Can one moving binary account for two timing analyses?

**17 December 2026.** A common orbit and precessing spin give acceptable clock delays in both analyses of PSR J1757−1854. Two recording systems at Green Bank saw strongly correlated fluctuations. Allowing for that correlation changes which orbital histories survive the timing checks. This is a result about the observer model. The same effect occurs with the GR advance. A separate sensitivity to spin fitting remains large.

[Six-year data](https://doi.org/10.26185/647e84c9b6a9b) · [Earlier estimator](arrivals.md) · [Physical assumptions and observations](j1757.md) · [Receiver comparison and adverse controls](receivers.md) · [Runs and reproduction](receivers.md#replay)

![Receiver noise correlations and tests after deleting each observing year](../../../build/double-action/receiver.png)

## Two readings of one state

The objective part specifies two masses, their orbital phase and relative motion, the material moment of inertia and one spin direction. Between emissions the line of sight to the rotating beam changes. For each pulse the observation part predicts orbital propagation and aberration, converts the delay into a timing residual and applies the same estimator used on the earlier data. During simultaneous reception two digitizers sample fluctuations in the same telescope signal. Their outputs provide a direct check on an observation assumption without having to infer the force from those fluctuations.

The worked example uses the [previously selected smooth, supported 12 km star](j1757.md#a-concrete-shared-state), earlier shape $\zeta=0.905$, polarization solution 2 and 13.85 kpc. The distance was selected using the apparent decay. It has no status as an independent distance measurement. At this calibration the alternating model gives apparent masses 1.339034 and 1.393820 solar masses, $I=1.42635\times10^{38}$ kg m² and spin precession 3.07487°/year. Keep the 8.50 kpc alternative, the unfavourable central dispersion distances and all four polarization solutions.

| Clock estimate in µs | Published | Alternating | GR advance | Alternating residual | GR residual |
|---|---:|---:|---:|---:|---:|
| Earlier constant orbit, deformation fixed to zero | 3587.2 ± 1.5 | 3589.267 | 3589.270 | +1.378σ | +1.380σ |
| Later fit allowing deformation | 3593.1 ± 3.3 | 3594.555 | 3594.558 | +0.441σ | +0.442σ |

The [earlier table](https://arxiv.org/pdf/2305.14733#page=13) and [later Table 2 and Figure 4](https://arxiv.org/pdf/2606.23926#page=5) reuse arrivals. The earlier fit conditions on zero deformation. Its forecast changes from [3588.11 µs with a single effective epoch](arrivals.md) to 3589.27 µs when we propagate the orbit and project the entire series through that estimator. The additional shift is about 1.16 µs. It exceeds the 0.003 µs separation of the two force prescriptions. For solution 4 the alternating predictions are 3587.771 and 3594.550 µs, with GR values 3587.774 and 3594.553. The two geometries remain viable. Retain the later study's distinct fit with deformation suppressed and the [original clock decision](j1757.md). No measurements were merged or removed.

For solution 2 the earlier predicted minus printed readings in quoted errors are as follows. The [calculation](shared.py) fits a noiseless time series with the older instrument and constant orbit design, removing the deformation column. It includes the orbital phase response to the changing beam. It removes the actual residual column before calculating the prediction.

| Earlier quantity | Alternating | GR advance |
|---|---:|---:|
| Proper motion in right ascension | +0.151 | +0.151 |
| Proper motion in declination | −1.724 | −1.728 |
| Projected axis | −0.674 | −0.675 |
| Eccentricity | +0.279 | +0.280 |
| Period | −0.099 | −0.096 |
| Periastron epoch | +0.353 | +0.353 |
| Longitude | −0.478 | −0.480 |
| Advance | −0.016 | −0.015 |
| Einstein delay | +1.378 | +1.380 |
| Orthometric ratio | +0.009 | +0.009 |
| Orthometric amplitude | −0.055 | −0.054 |
| Period derivative | +0.963 | +0.959 |

The alternating model gives later apparent deformation 6.025 ppm (+0.446σ), amplitude 5.089 µs (+0.989σ), shape −1.000σ and apparent decay −5285.33 fs/s (−1.665σ). Intrinsic decay is −5274.03 fs/s. The GR advance gives 6.025 ppm, 5.089 µs, the same shape and −5285.35 fs/s. Retain the existing two-error cuts and the inside of the 98% joint clock section with its inward plotting tolerance. The nine-year arrivals and full covariance are unavailable here. This second comparison uses the published timing parameters. In particular we have yet to reproduce the later estimator on its own recordings.

## How the state changes between emissions

Use the [moving-pair laws](derivation.md) and [earlier convention](j1757.md#what-the-observer-receives) for the shared terms. The competing calculations change the advance. The clock, shear loss, radio propagation and spin laws include substantial shared physics. In [beam.py](beam.py), set $D=1-e^2$, start from the polarization phase at MJD 58499.132033148, advance it at the predicted spin rate and take changes relative to MJD 59081, the assumed effective epoch for the long fit. For $c_i=\cos i$, $s_i=\sin i$, misalignment $\delta$, spin phase $\Phi$ and $l=\cos\lambda$,

$$
l=c_i\cos\delta-s_i\sin\delta\cos\Phi,\quad
A=\frac{x(\cos\delta-lc_i)}{\nu P s_i^2\sqrt D(1-l^2)},\quad
B=-\frac{x c_i\sin\delta\sin\Phi}{\nu P s_i\sqrt D(1-l^2)}.
$$

Use the [Damour–Deruelle timing convention](https://www.ihes.fr/~damour/Conferences/DamourDeruelleAIHP86.pdf#page=13). Constant aberration at the reference is absorbed in the fitted elements and $\delta_{\theta,\rm app}=\delta_{\theta,\rm int}-A_*/x$. At true anomaly $f$ add

$$
\Delta A[\sin(\omega+f)+e\sin\omega]
+\Delta B[\cos(\omega+f)+e\cos\omega].
$$

For conserved total angular momentum along the sightline at first spin order, the orbital plane gives $\Delta x_{\rm LT}=x c_i(S/L)\Delta l/s_i^2$. Add the [leading orbit-averaged losses](https://academic.oup.com/mnras/article/506/1/1007/6311828) $\dot x=2x\dot P_{\rm quad}/(3P)$ and

$$
\dot e=\frac{19}{18}\frac{eD(1+121e^2/304)}{1+73e^2/24+37e^4/96}
\frac{\dot P_{\rm quad}}{P}.
$$

Apply these slow changes with the actual fast orbital derivatives at 23,627 arrival times. [Preparation](cameron.py) checks both angular responses against independent ±10 µs perturbations of A0 and B0 in PINT to $2\times10^{-8}$ absolute tolerance. With 4, 6, 8 and 12 Chebyshev nodes the largest sampled A errors were 0.00721, 0.000158, 0.00000343 and $1.54\times10^{-9}$ µs across 1,027 dates, 108 interiors, five advances, four polarization solutions, nine spin choices and 17 shapes. Peak changes of A, B and x were 1.880, 0.360 and 1.597 µs and the eccentricity change reached 0.01031 ppm. These are sampled interpolation checks. They leave the physical truncation error open.

We also [recomputed the nonlinear DDH delay](nonlinear.py) on every observation for the two worked geometries with the alternating and GR advances. Directly changing the projected axis, eccentricity, aberration coefficients and remaining binary elements changed any delay by at most 0.094 ns compared with the linear prediction. Refitting the nuisance columns under shared noise changed a score by at most 0.000221 across the 36 checks. The largest recomputed score was 20.551. These comparisons keep the astrometric derivatives, error model and constant reference linearized. They test four examples, without bounding every possible trajectory.

At the paper's orientation and test inertia, the four plane rates in fs/s are +1.64, +2.37, −1.96 and −2.60 against +1.65, +2.39, −1.97 and −2.62 from [Cameron et al., Table 5](https://academic.oup.com/mnras/article/523/4/5064/7199784). Across the grid, total apparent axis rates span −5.11 to +22.31 fs/s and eccentricity rates +0.075 to +3.943 in $10^{-15}$/s, below the earlier 340 and 23 upper limits. These rates are predictions. The longitude of the ascending node is unknown. We omit the proper-motion contribution to axis drift, approximately bounded by $x|\cot i|\mu$ (about 0.2 fs/s), secular Doppler drift of x, spin-frequency change in A and B, pulse-shape evolution and within-orbit radiation reaction. The small interpolation errors do not cover those omissions.

## What was held fixed

[The transfer](tracks.py) uses the assumed common TCB time convention in differences about the released ephemeris, with the PINT TDB derivatives for these small changes. For 8,200 complete orbits and constant apparent derivative, let $z=-8200\dot P$. Then $P_{\rm early}=P\exp(z)$ and the elapsed time through second order is $8200P(1+z/2+z^2/6)$. Transfer longitude with the same advance. We use the TCB value of the released clock when subtracting the base point. The [older calculation](arrivals.md) used the numerically converted PINT central value and is replayed separately.

The arrival score is the weighted residual sum of squares less that of the unrestricted constant DDH fit with the **same** noise treatment. In both fits we eliminate phase, position, spin, dispersion and instrument offsets by weighted least squares. The constrained fit specifies both proper motions, axis, eccentricity, period, epoch, longitude, advance, clock, deformation, shape, amplitude and apparent decay. These 13 controls motivate a nominal 22.362 screen. Releasing the first two or first eight gives 19.675 or 11.070. A moving signal and the constant fit need not be nested. Scores can be negative. Fitting the calibration, trying many variants and reusing data preclude a confidence-level interpretation.

* **At the central orbital controls** the example scores 37.21 versus 3.72 when the first eight controls are released. Suppressing all time changes gives 45.07. Beam changes alone give 39.19 and plane plus radiation alone give 42.22. Across 513 shapes in solution 2 at 13.85 kpc, 60,130 of 174,524 later-compatible alternating states pass the central full-data screen. Releasing eight controls gives 173,809. No state in any branch clears all nine reductions. The lowest maximum is 32.43.
* **One calibration** uses only the main six-year fit to propose a regularized linear shift of the first eight controls. It minimizes squared residuals plus squared offsets in the later quoted error units, clips proposals at ±2 in each coordinate and recalculates the nonlinear state and kinematic correction. This is one proposal per state. It treats the later uncertainties as diagonal for the penalty. Correlations, reuse of observations and one linearization make a likelihood or global optimum claim inappropriate. For the alternating example the shifts in table order are −0.176, +0.357, −0.505, +0.265, −0.317, −0.646, −0.038 and +1.156. Hold this same vector fixed in every receiver and year comparison.
* **Sensitivity** uses 129 shapes, a second distance and the original full data, unscaled errors, Green Bank alone and six omissions of consecutive 365.25-day blocks starting at MJD 57405. With original weights the example scores 7.44 on the full sample, 24.58 omitting year two and 24.74 omitting year five. The GR values are 7.46, 24.61 and 24.77. All 43,632 later-compatible solution 2 alternating states at 13.85 kpc fail both deletions. The [paired instrument analysis](receivers.md) explains why that sensitivity changes. Deletions reuse the full-data calibration. These are influence checks, without a reserved observing campaign.
