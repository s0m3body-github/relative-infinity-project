# What one gravitational field explains at the Galactic Centre

**16 December 2026** · [Frozen designs and scheduler IDs](runs.md) · [Full numerical review](../../../../build/field-and-observer/centre/review.json) · [Reproduction](#audit)

**The exponential exterior passes a real test of shared motion and clock behaviour.** An early fit to S2 predicts its later positions and spectra, and the same central mass and distance can be carried into a separate calculation for radio telescopes. The observations do not select this exterior over Schwarzschild gravity. In particular, changing the radio frequency or the assumed shape of the emitting material reverses which field has the lower primary loss. We have no calibrated three-channel acceptance test.

## One trajectory and two stellar records

In the [new calculation](README.md) the proposed static clock and ruler determine the acceleration through stationary material phase. The earlier calculation supplied a common first post-Newtonian orbit. The new one integrates a different equation for each exterior. The phase principle and the rules for reading light remain assumptions. This is a stationary spherical test of one branch of Hajduch's proposal.

The 96 early spectra and 40 early position pairs in [Do et al.'s release](https://authors.library.caltech.edu/records/sgk8r-c8d85) set each model's orbit and instrument corrections. Five later position pairs and 19 later velocities supply 29 reserved values. All 15,360 resampled fits resolved. The fixed rule rejects a joint upper-tail fraction below 0.05. These fractions describe the model of forecast errors, not the probability that a theory is true. The velocity errors share uncertainty from the orbit.

| Early fit and observation rule | Sky RMS, mas per coordinate | Spectral RMS, km/s | Joint tail | Spherical capture diameter, µas |
|---|---:|---:|---:|---:|
| Exponential | 0.4450 | 88.95 | 0.5883 | 52.765 |
| Schwarzschild | 0.4450 | 88.95 | 0.5883 | 50.432 |
| Single reciprocal transfer | 0.4450 | 88.95 | 0.5809 | 53.818 |
| Flat spatial ruler | 0.4856 | 110.94 | 0.4347 | 26.396 |
| Altered quadratic clock | 0.4366 | 83.88 | 0.6082 | 58.451 |
| Earlier light and spectrum approximation | 0.4552 | 95.72 | 0.5692 | 52.782 |
| Remove clock terms in spectroscopy and refit | 0.6265 | 193.75 | **0.0370** | 53.427 |

The primary exponential orbit gives 3.9050 million solar masses and 7.9429 kpc, or 4.8528 µas per gravitational radius. The two main models differ by at most 0.0000132 mas and 0.00486 km/s in their reserved forecasts. Both give a sky tail of 0.960 and a spectral tail of 0.595. Even the largest exponential spectral error of −169.77 km/s is shared to high precision. The control omitting the proper-rate factor still passes the sky test (0.895) and fails spectroscopy (0.037). The constraint is on the combined velocity and gravitational shift. This test cannot determine the two terms separately.

**An extra observation can reject a law that passes S2.** Giving space a flat ruler passes S2 but produces a solar-limb deflection discrepancy of 14.71 quoted errors on the [existing eclipse data](../../../solar_deflection/README.md). The altered quadratic clock gives a smaller velocity RMS on S2, yet predicts 50.14 arcseconds per century for Mercury's central advance, far from the [inferred 42.9799 ± 0.0009](../../mercury/README.md). The exponential, reciprocal and GR laws give 42.98. Their 220 archived Mercury ranges use the same leading many-body model. This reuse does not establish their higher-order dynamics.

### September and statistical stability

The new main laws pass all eleven frozen comparisons, which are related reductions of the same observations. The correlated primary tail is 0.5974. The eight maser choices give 0.5426–0.6124. The authors' flagged 3 September 2018 position merits special care. The earlier [shared-orbit analysis](runs.md#completed-precision-check) failed when that position was included (0.0272). The new calculation gives 0.0775, from only nine exceedances in 128 scoring draws plus the one-count correction. The change involves both physics and simulation settings.

As a **post hoc numerical check**, interchange the halves used to estimate the covariance and the tail. The flagged tail becomes 0.0233, changing the decision. In 128 deterministic permutations of those same draws, 69 reject each main law. In the primary comparison none of the 128 rearrangements reject either main law. For the omitted-clock control 124 of 128 reject. These proportions measure sensitivity to the split and are not new independent observations. Preserve the original failure, the new nominal result and the unresolved sensitivity. The separate [IRS 15NE numerical issue](repair.md) passed its precision replay with the old threshold.

## How much of the radio signal is predicted?

The nominal radio calculation independently reran the deterministic stellar fit using the same inputs. We compared the saved state in all nine matching orbital and radio panels, including the primary, correlated and full seven-maser calibrations for both main laws. The worst forecast discrepancies were below 0.000002 mas and 0.00046 km/s. **Using the exact signed stellar residuals saved with the radio state kept all nine joint tails unchanged** with the corresponding forecast covariance and simulation draws. The radio fit never adjusted the stellar mass or distance.

The central field determines the optical paths. It does not determine the emitting plasma in this calculation. We selected emission parameters separately for each law using 6 April 2017 low-band HOPS power. We then held the choice fixed across [the released EHT measurements](https://dc.cyverse.org/dataset/first_sagittarius_a_eht_results_calibrated_data). The light curves had already normalized the data. Two pipelines process the same campaign. We scored the normalized structure, without predicting its absolute luminosity or time evolution.

| 7 April, asymmetric emission | Exponential loss | GR loss | Lower loss |
|---|---:|---:|---|
| Low band, HOPS, primary | **0.08523** | 0.08709 | Exponential |
| Low band, CASA | **0.07316** | 0.07386 | Exponential |
| High band, HOPS | 0.07493 | **0.07293** | GR |
| High band, CASA | 0.07790 | **0.07472** | GR |

The [predeclared loss](radio.md#signed-tests) compares transformed powers and weights each five-minute telescope-pair bin equally. The primary comparison uses 17,529 underlying records in 963 bins. The 2.14% smaller loss for the exponential model is a relative score difference. It has no calibrated significance level. Both main laws chose the smallest radius and strongest asymmetry available on the grid. A wider, independently constrained family could move either forecast.

* A circular source reverses the primary ordering (0.11010 versus 0.10798). The asymmetric exponential model has lower loss in only four of nine primary angular-scale and scattering choices and 13 of 27 including two additional stellar calibrations.
* The exponential law has lower untransformed power RMS in all four asymmetric comparisons. This is a different weighting. The primary circular model has smaller raw RMS still, despite worse transformed loss. Preserve both metrics.
* The primary difference favours the exponential in 10 of 24 half hours. Removing any one half hour from scoring leaves the aggregate sign unchanged. In a post hoc station check, omitting all Arizona baselines from scoring alone reverses the difference from −0.001861 to +0.000200. All original baselines remain in the primary result.

### Why the triangle test needs both orientations

The two main laws chose the same emission parameters at the nominal setting. Refining the quadrature changed the preferred direction from 225° to 45° for both. In this image family rotating the bright side by 180° conjugates every complex visibility. Power is exactly unchanged. All discrete changes between coarse and fine settings for the two main laws were reversals of this kind. Tiny numerical differences can decide the direction in a power-only fit. The complex product around a triangle retains the sign of its phase even as station phase offsets cancel.

On the 612 primary April 7 triangles the recorded orientation gives complex-product RMS 0.005146 for the exponential law and 0.005411 for GR. Conjugating each forecast while keeping the same observations gives 0.004818 and 0.005073. The circular models give 0.004732 and 0.004710. This is a diagnostic of the emission and observation assumptions. Do not select the orientation by the held data. A future test can determine orientation from an earlier independent phase record and predict a different triangle on the reserved day.

### How easily one law can imitate the other

In the [simulated substitutions](radio.md#can-false-explanations-survive) with nominal scattering, each law could mimic the other within 0.01 normalized power RMS in all six noiseless trials. The generating law had the smaller loss in the noiseless controls. With thermal noise the wrong law gave a strictly smaller held loss in 52 of 192 paired trials. With additional station gain errors this happened in 68 of 192. These counts describe the simulation design, not odds for either field.

The 4.63% difference in the two spherical capture diameters is real within the specified laws. The measured brightness distribution need not show that same difference. Retain the distinct published [EHT Table 2 calibrations](https://arxiv.org/pdf/2311.09484#page=12). The exponential excess falls in the Keck 68% interval [−14%, +5%] and outside the VLTI interval [−17%, +1%]. Zero lies in both. The intervals overlap, use the same image and involve different stellar priors. Neither merging them nor treating them as independent votes is justified. The [original shadow discrepancy](../../../compact_binary/strong_fall/README.md) remains open.

## A static field does not fix a propagation law

The [radial experiment](field.md) kept the same static load and changed what each region stores during motion. The two assumed storage laws give different propagation speeds by construction. For example, for the exponential field with q = 1 and amplitude +0.00001, the outer receiver's pulse peak occurs at 7.002 or 9.010 in simulation units. The optical path through the quiet background takes 9.008. The optical storage law uses the light index as an input. These times provide no empirical measurement of gravity's speed.

**All ten panels miss the original 1% refinement requirement.** In 100 matched physical settings, the closest receiver met it in 100, the middle receiver in 28, and the farthest in zero. The maximum final discrepancy was 1.786% with uniform storage and 3.221% with optical storage. The energy defects were all below 0.00000361 of initial energy. The median change in the trace shrank about fourfold with each of the last refinements. Energy conservation alone is a poor test of pulse shape.

A new analytic check is possible for uniform storage. Multiplying the radial perturbation by r reduces the continuum equation to the ordinary one-dimensional wave equation. The specified initial velocity launches a purely outgoing pulse. No boundary signal returns during the record. For amplitude a the exact perturbation is

$$x(r,t)=\frac{a}{r}\max(0,1-4(r-5-t)^2)^5.$$

Evaluate each law's clock at that perturbation and use the exact peak at the 769 common sample times as denominator. The worst errors across all 50 uniform settings at the outer station are 34.93%, 9.48%, 2.38% and 0.596% on 512, 1,024, 2,048 and 4,096 intervals. All 150 finest uniform clock traces meet 1% against this exact solution on those samples. This explains why comparison against the coarser mesh was pessimistic here. No such certificate is established for optical storage. The original criterion stays failed.

## What to do next

First test a fixed field with a better constrained observation calculation. Determine the emitting orientation from calibration-day triangle phases, reserve different triangles and the following day, and keep both bands and pipelines. Require the candidate to beat deliberately wrong exteriors under the same calibration and the same source freedom before interpreting the radio ranking. Replay the flagged S2 comparison with enough draws to resolve a tail near 5%. For the optical pulse, use an independent high-order solver or a finer mesh on the adverse outer receivers before drawing a timing conclusion.

## Audit

All 1,827 jobs finished on 16 December 2026. The last scheduler result arrived at 12:22 UTC. We verified the [terminal digests](digests.json), every parent chain, pinned revisions and completed step receipts, then replayed the reductions from saved records. This reuses the fitted trajectories, simulated draws and recorded signals. It does not repeat the expensive calculations. All decisions and Monte Carlo counts matched. Computed stellar statistics allow small floating-point differences. One flat-ruler shadow excess differed by about 10⁻¹⁶ in the local replay. Signed records are in the [scheduler packets](runs.md) and [review output](../../../../build/field-and-observer/centre/review.json).

After fetching the six studies following [these instructions](runs.md#what-to-collect), run from the project root.

~~~sh
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
build/lunar-rotation/env/bin/python -B -m gravity.orbits.s2_redshift.centre.review
build/lunar-rotation/env/bin/python -B -m unittest gravity.orbits.s2_redshift.centre.test_review
~~~
