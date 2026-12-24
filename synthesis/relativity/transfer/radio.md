# Can one bright side explain both radio readings?

**16 December 2026.** A second estimate of the bright side resolves the sign disagreement in the primary April 7 comparison. A second disagreement remains. The image that predicts radio power better can predict the simultaneous products of three telescope baselines worse. A more flexible static image improves the training fit yet transfers poorly at nominal calibration.

[Original April 6 observer and April 7 tests](../motion/README.md#sagittarius-a-radio-protocol) · [Data and physical assumptions](../../../gravity/orbits/s2_redshift/centre/radio.md) · [EHT processing](https://doi.org/10.3847/2041-8213/ac6675) · [EHT analysis of variability](https://doi.org/10.3847/2041-8213/ac6736)

## The earlier sign discrepancy begins on April 6

The original AA–AZ–LM triangle determined the sign of a dipole selected from power, which cannot distinguish opposite sides. The [orientation calculation](../motion/orientation.py) holds the radial profile, modulation strength and axis fixed. The other 22 April 6 triangles have no baseline in common with the original triangle. They use the same power calibration and share stations. Choose the sign with the smaller April 6 covariance-weighted loss on those triangles, freeze it and forecast the next day.

For both alternating contacts and GR, the 22-triangle reading favours the opposite side in **102 of 102 settings**. Removing any one five-minute block leaves the decision unchanged. There are two settings in which a baseline deletion changes the sign. At nominal calibration all 2,048 block resamples favour reversal. The chosen orientation transfers better to April 7 low-band HOPS in all 102 settings, to low-band CASA in 102, high-band CASA in 96 and high-band HOPS in 76. These are sensitivity checks of one dataset. The choice of this follow-up was informed by the earlier reversal.

That localizes an ambiguity within the original day's orientation calibration or assumed image. A change of source orientation overnight is unnecessary to account for the original sign result. An error in any particular telescope has not been established. Keep the original reading. These are two estimators of an assumed image direction derived from different products. Merging their scores as if they were incompatible measurements of one scalar would discard the diagnostic.

## Does extra angular structure solve both measurements?

Compare the same alternating exterior at the primary S2 scale, nominal scattering and 224 quadrature points. Each row has a single profile and modulation across both observables. Lower loss is better. Power uses binned, noise-corrected squared amplitudes and the earlier squared inverse-hyperbolic-sine difference. Closure uses the simultaneous oriented triple products with the same April 6 covariance as before. The two loss columns have different units and no justified exchange rate.

| Pattern | April 6 power | April 7 power | April 7 closure |
|---|---:|---:|---:|
| Original dipole, single triangle | 0.06534 | 0.08709 | 2.40719 |
| Same dipole, 22 triangles | 0.06534 | **0.08709** | 2.35824 |
| Independently fitted circular | 0.12980 | 0.10798 | 2.30096 |
| Even modulation only | 0.08430 | 0.12113 | **2.27227** |
| Dipole plus even modulation allowed | **0.05722** | 0.13356 | 2.32711 |

The unrestricted fit improves April 6 power. In the 102 primary-table settings for each exterior it never beats the better of the circular and the original panel dipole in both columns at once. The even family does so in 28 alternating settings, 28 GR settings, 28 exponential settings and 32 harmonic settings. Preserve the nominal result. Choosing a scale from the April 7 scores would reuse the target for calibration. No fixed acceptance criterion for these radio scores has been established.

### Static transfer calculation

The [calculation](modes.py) multiplies the radial brightness by

$$1+d\cos(\phi-\alpha)+q\cos[2(\phi-\beta)],\qquad d+q\le1,\quad d,q\ge0.$$

The restriction ensures nonnegative intensity. The Fourier factors of the two harmonics are $-i J_1$ and $-J_2$ with the corresponding angular cosines. The even part can change the power without introducing an imaginary visibility. Integrate the same radial state on all baselines. There are 108 radial profiles and 685 allowed angular settings before selecting the dipole sign. The five families are circular, original dipole, finer dipole, even and unrestricted. Freeze the power minimum in each family, then choose its one remaining sign on the training panel. The finer dipole repeats the original prediction at nominal calibration. An independent angular integral checks both transform signs.

Each exterior has 102 combinations of stellar reference frame, angular scale, scattering and numerical resolution. The four exterior options yield 408 jobs plus a reduction. The held table contains 10,774 eligible products, with the three alternate April 7 tables preserved. The [alternating continuum identity](../../../gravity/spherical_collapse/exchange/README.md) predicts the agreement of the alternating and GR reductions. The absolute scale comes from the earlier stellar history. It is not fitted to the radio residuals.

## Two live attempts to resolve the remaining discrepancy

### One fluctuating source across the array

The [variability study](variability.py) assumes a common brightness orientation across all simultaneous baselines, with a distribution over exposures. A single angular state produces a vector of complex visibilities $V$. Power measures the mean of $|V|^2$. The oriented triple product measures the mean of $V_{AB}V_{BC}V_{AC}^*$ formed **before** averaging across orientations. Multiplying three separately averaged visibilities can give a different sign. A two-state executable example gives −4 for the simultaneous ensemble product and +6 for the product of means.

Use one circular state and four axes with either bright side. Fit the total probability on each axis from training power. For axis masses $p_0,\dots,p_3$, power depends only on their sum, $p_0-p_2$ and $p_1-p_3$. Retain all grid decompositions giving the same moments. With fixed masses the differences of opposite-side probabilities lie in $[-p_i,p_i]$. Minimize the training closure quadratic by checking every face of this box. The two side probabilities are $(p_i\pm s_i)/2$. The residual Gram matrix uses exactly the same simultaneous submatrices of the April 6 covariance as the original estimator.

Compare the deterministic sign, balanced signs and fitted sign mixture on the same axis. Compare activity grids with steps 1/8 and 1/16 at amplitude 0.7 and the 1/16 grid at amplitude one. Keep the circular reference and the coherent mean-image result for each ensemble. There is no model here for the correlation time of the source. These are conditional moment forecasts, without an independent variability lifetime or pixel-by-pixel reconstruction.

### One rotating pattern with explicit light travel

The [rotating study](pattern.py) uses the S2 mass for the clock as well as its angular scale for the image. Let $u=GM/(rc^2)$ in isotropic coordinates, $A=-d\log f/du$, $B=d\log h/du$, $R=h/u$ in mass-length units. A circular extremum of the common matter phase gives the coordinate angular frequency

$$\Omega\,GM/c^3={f\over R}\sqrt{{uA\over1-uB}}.$$

Schwarzschild and the alternating exterior give $R^{-3/2}$. The pattern trials use both senses at $R=6,7,8,9,10,12,14,16,20,24$. This is an assumed excitation pattern on the static emitter. There is no independent observation of a gas annulus at these radii. Motion-induced beaming, evolution of the amplitude, scattering variability and the spin of the central source are left out.

For impact parameter $b$, define $n=h/f$ and $\mu^2=1-b^2/(nr)^2$ in mass-length units. From the observer to the emission site integrate $d\psi=b|dr|/(r^2 n\mu)$ and $dT=n|dr|/\mu$. Outside 48 subtract the common radial propagation to infinity. This leaves an impact-dependent finite delay. For a turning ray compute the near and far contributions on opposite sides of the turn, with different times and polar angles. Use the original radial emissivity on both legs. Integrating the Legendre interpolant from a segment endpoint to each quadrature node gives partial travel times. The tests recover the original static radial brightness and the flat exterior integrals.

Use a spherical dipole perturbation proportional to $\sin\psi\cos(\phi-\alpha-\Omega[t-T])$. Its amplitude falls linearly from full strength to zero as $|\Omega|R/f$ goes from 0.8 to 1 in natural units. The phase origin is arbitrary and fixed on April 6. Advance the clock by a full day plus the UTC time difference on April 7. Use nominal mass and scale, joint ±3.4% changes and separate ±3.4% mass changes at fixed angular scale. Those changes are sensitivities. The nominal time is the timestamp assigned to each integration.

Fit a stationary pattern, a nonzero rotating pattern including delays, and a separately fitted rotating pattern with the delays suppressed. A fourth control drops only the delays after freezing the retarded pattern. Keep both rotating fits even if the stationary one has lower training loss. Fit power before the panel sign and retain the whole training radius scan. Compare the next day's power and triple-product errors separately. A failure could indicate the wrong emission model, rotation period or coherence assumption. It would not by itself reject propagation at light speed.

[Queue and verification](README.md) · [Verified orientation](../../../build/motion-parity/motion-orientation-result.json) · [Angular study](../../../build/causal-parity/transfer-modes-result.json) · [Matched counts](../../../build/causal-parity/summary.json)
