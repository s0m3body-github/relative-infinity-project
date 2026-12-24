# Rotation, clocks and the calibration of the observer

**16 December 2026.** The [first parity campaign](../parity/results.md) found an alternating static exterior that agrees with Schwarzschild and a separate mass-ratio rule for delayed binary stress. The new [rotation calculation](rotation.md) connects the exterior clock to moving matter at first order in stationary rotation. It gives the correct thin-shell benchmark when the material carries supporting pressure. The existing measurements leave other continuations viable. **GR and SR experimental parity for one complete model remains open.**

## What the clocks tell us

### One Earth, two observations

The measured angular momentum of Earth supplies a common source. Compare the flight gyroscope's west–east drift and the orbital-plane rotation from laser ranging using the [existing calibrations](../../../foundations/local_dynamics/contact_clock/recoil/README.md). Residuals are prediction minus observation.

| Reading | Observation | Current rule | GR | Signed residuals, current / GR |
|---|---:|---:|---:|---:|
| [Gravity Probe B](https://doi.org/10.1103/PhysRevLett.106.221101), mas/year | −37.2 ± 7.2 | −39.220 | −39.2 | −2.020 / −2.0 |
| [LARES-2 plus LAGEOS](https://www.nature.com/articles/s41586-026-10715-0/tables/2), mas over 14 days | 2.352 ± 0.0019 | 2.352716 | 2.352716 | +0.000716 / +0.000716 |

A common multiplier of the mass-current response must lie in **[0.996113, 1.003279]**. The second observation sets both edges. Each comparison uses 1.96 reported standard errors. The satellite arc adds 0.004705 mas for its separate systematic budget. This is a feasibility interval under the published reductions. It excludes zero current. It cannot determine the pressure contribution to Earth's angular momentum because that angular momentum is supplied as an input.

### The Double Pulsar

Use the [previously fixed projected orbit and scintillation controls](../../../gravity/compact_binary/strong_fall/moving_shell/stress/observations.md). This comparison starts from the intrinsic period derivative in [Kramer et al., Eqs. 20 and 42–45](https://arxiv.org/pdf/2112.06795#page=23), before subtracting the spin-down contribution. All derivatives here are in units of 10⁻¹² s/s. The observation is −1.247752 ± 0.000079. Preserve the earlier corrected −1.247782 ± 0.000079 test as a separate reduction of the same timing.

The earlier weak shear law supplies the 1/5 coefficient. The eccentric quadrupole uses the two projected axes, period, eccentricity, tilt away from edge-on and Kepler mass conversion. For the pulsar A moment of inertia add +0.000023 per 10³⁸ kg m². The reference uses the published +0.000029 central correction with quoted uncertainty 0.000002. The comparison fixes its central value. The published −0.0000175 higher-order radiation term is a separate sensitivity in the packets. It has no derivation here from the finite rule.

At 1.9° and the central orbit, the leading term is −1.250500. At 12 km with density proportional to 1 − (r/R)², the supported-shell inertia is 1.42750 × 10³⁸ kg m². The residuals are **−0.002715** for this model and **−0.002719** for the reference. Both miss at the central orbit. Use a two-error timing window and vary only the projected B axis within its independently measured 1.5161 ± 0.0016 light-seconds, allowing twice that error.

| Tilt | Supported profiles passing with B fixed | Profiles allowing the same B as the reference | Common B across all three rotation rules and all profiles, light-seconds |
|---|---:|---:|---:|
| 0.9° | 36 / 36 | 36 / 36 | 1.516012–1.516142 |
| 1.9° | 0 / 36 | 36 / 36 | 1.514746–1.514875 |
| 2.9° | 0 / 36 | 0 / 36 | None |

The intervals shown round inward. The 1.9° witness 1.51481 is 0.81 reported errors below the measured central axis. This profiles a measured input against timing. It establishes feasibility only. The 2.9° miss is conditional on the other central orbit inputs and the stated B range. There is no independent determination of a preferred spin rule.

The [108 grids](rotation.py) span the pressure, bare and unloaded rules, radii 10–14 km in 0.5 km steps, and four prescribed density shapes. These are constant, 1 − x², (1 − x²)² and sin(πx)/(πx) with x = r/R. They are sensitivity models for tangentially supported shells. No neutron-star equation of state was measured in this calculation. Each grid uses 64, 512, 4,096 and 32,768 layers. At the central tilt, the stress branch spans 0.879–2.470 × 10³⁸ kg m². Changing the last two resolutions alters the inertia by at most 7.91 × 10⁻⁸ in those units. The distinct singular-profile test has surface shift error below 4.27 × 10⁻⁶ in this branch. Roots use 25 bisections over a 0.0064 light-second interval, a final bracket below 2 × 10⁻¹⁰. The code checks the endpoint and central ordering. These are numerical diagnostics, with no bound on stellar modelling error.

## One white-dwarf binary through two apertures

### Select the optical calibration without using the clock

Use the [Gemini archive and detector model](../../../gravity/compact_binary/j0651/secondary/quadrature/README.md). The [portable eclipse calculation](vendor/README.md) reproduces the original held 157 measurements with fitted secondary speed 304.4501 km/s and squared residual sum 148.6424. The [new adapter](optics.py) keeps the 691 exposures, the alternative cut on the displaced centroid, the original cycle labels and the MMT velocity input. Calibration uses training cycles only. Fit the physical parameters using one aperture. Carry them intact to both target apertures, recalibrating only the linear detector coefficients on the training exposures of each target. For each of 690 common held exposures average the two squared standardized residuals. The two measurements share photons. The average is a descriptive loss.

| Training split, nominal Roche shape | Five pixels | Seven pixels | Seven minus five | Cycle scatter of the difference |
|---|---:|---:|---:|---:|
| Four folds, displaced exposure cut | 658.01 | 662.02 | +4.01 | 4.26 |
| Leave each of 36 cycles out, cut | 656.91 | 663.06 | +6.15 | 3.49 |
| Four folds, all exposures | 658.01 | 665.38 | +7.38 | 4.94 |
| Leave each cycle out, all exposures | 656.86 | 663.78 | +6.92 | 3.96 |

The five-pixel calibration has lower total loss in 17 of 18 comparisons. Each of those 17 keeps its sign when any one cycle's contribution is removed. The cut ensemble comparison favours seven pixels by 0.40 and changes sign under deletion. The controls include the freely modulated light, two gravity-darkening values, a finer calculation, sequence timing and comparison-star ensemble. These comparisons reuse the same data. The scatter is the sample standard deviation of cycle differences times the square root of the number of cycles. Overlapping training sets limit its interpretation.

**Keep the nominal five-pixel reduction and report both.** The full fit with seven pixels that meets the clock criterion still demonstrates feasibility. Under the cut, the 36 leave-one-cycle fits meet all optical gates plus a common timing response in 3 cases with five pixels and 15 with seven. With four folds it is one of four for each. The independent light check gives no reason to promote the wide aperture on timing grounds. The two reductions of the same exposures are correlated calibration alternatives. Keep them separate from a merged interval for contradictory independent measurements.

### Repeat the calibration with coherent orbital errors

The orbit-block perturbation uses one random sign per cycle, a residual degrees-of-freedom correction and a normal perturbation of the primary velocity. Each fold and draw shares its perturbations between apertures and model choices. It keeps the fitted noise levels fixed. There are 384 draws per fold, 1,536 per row below and 12,288 in total including the free-modulation alternatives. A shared solution must pass both stellar boxes, both velocity checks, inclination and the same spin fraction for the survey and eight eclipse times under GR and both mass-ratio returns.

| Roche calibration | Fits at a bound | Optical gates | Optical gates and shared timing |
|---|---:|---:|---:|
| Five pixels, cut | 150 | 309 | 134 |
| Seven pixels, cut | 126 | 248 | 96 |
| Five pixels, all | 150 | 311 | 134 |
| Seven pixels, all | 96 | 281 | 107 |

All draws returned solutions. In the free-modulation controls 1,256 to 1,316 out of 1,536 reach a parameter bound and only 3 to 7 clear all gates. These counts describe the sensitivity of the fitting procedure. They do not give probabilities of the theory or the apertures being correct.

### Does the new spin inertia change that conclusion?

[Compute both interiors](white.py) for 820 entries, comprising ten named fits and two 405-entry series from the [previous binary study](../parity/binary.py). Some entries reuse the same observations and some impose a hypothetical velocity. Use the common index-1.5 polytrope and each of the 577, 581 and 582 primary profiles with the same secondary. Keep the [archived mode kernels](../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/structure/overlap/README.md), mass-ratio delayed share and failed quarter control. Apply the same geometry and feedback to the reference. The shell calculation replaces only the angular response in the spin reservoir. Use the ratio to the discrete Newtonian inertia to retain the independently calibrated zero-compactness value. Also save the unnormalized change. Assuming tangential layer support for these density profiles is an approximation.

No linked feasibility decision changes in the 12 combinations of material and rotation rule. The largest synchronous rate change at 4,096 layers is 0.000120 in units of 10⁻¹² s/s. The last two meshes differ by less than 6.2 × 10⁻¹² in the dimensionless feedback. In contrast, the aperture changes the supported common-profile prediction by **1.00905** in the rate units.

| Aperture | Mass-ratio spectrum | Prompt GR | Eight eclipses, squared discrepancy | Eleven eclipses, squared discrepancy |
|---|---:|---:|---:|---:|
| Five pixels | −7.932285 | −8.203808 | 10.21 / 10.56 | 28.53 / 28.49 |
| Seven pixels | −8.941335 | −9.202205 | 11.92 / 12.55 | 28.48 / 28.51 |

Both pass the eight-arrival limit 15.51. Both miss the eleven-arrival limit 19.68. The survey range is −9.5225 to −8.4557. The wide fit allows a common spin response from 0.06783 to 1. Restoring the displaced exposure in that fit fails the optical gates. The change in spin inertia cannot resolve the discrepancy in the nominal light calibration.

## Sagittarius A* radio protocol

[Apply one observed covariance](radio.py) to every law. Keep the [earlier emission and sign selection](../parity/closure.py) fixed, using April 6 low-band HOPS power and the AA–AZ–LM triangle for orientation. No April 7 observations enter the image or covariance calibration. Use the same S2 orbit, screen and numerical controls as before for each case. The four exterior options now include an explicit integration of alternating contacts.

* On the 22 other April 6 triangles with no edge from the orientation triangle, centre the complex triple products within each triangle over the day. Normalize each observed column by the square root of its own residual degrees of freedom. Fill absent fluctuations with zero. Form the Hermitian product matrix. Shrink halfway to its diagonal to limit the effect of nearly repeated channels. This preserves a positive matrix under subsetting. The resulting descriptive metric includes changing projected geometry, source variability and instrument scatter. It does not isolate a pure measurement covariance.
* For each simultaneous April 7 group invert only its observed submatrix and score the complex residual with that inverse. Divide the total by the number of products. Use the training median variance and zero cross terms on previously unseen triangles. The principal comparison keeps all 10,774 eligible products, including 1,075 on five new triangles. Retain the original unweighted loss, diagonal weighting, a covariance centred in five-minute bins, a phase-only loss of 1 − cos Δ, the training-covered subset and the opposite image.
* Pair each model to GR on all four April 7 reductions. For the primary table, drop each baseline in turn and recompute the covariance inverse. Also delete each five-minute block's contribution. Keep the full-array comparison primary. The archive, sign controls and alternate reductions overlap. There is no calibrated radio acceptance threshold.

### Results on the reserved day

The [paired summary](../../../build/motion-parity/summary.json) and the [409-job reduction](../../../build/motion-parity/motion-radio-result.json) retain the alternate controls. These are weighted losses per product. Smaller is better.

| Exterior | Low HOPS | Low CASA | High HOPS | High CASA | Low HOPS, reversed image |
|---|---:|---:|---:|---:|---:|
| Exponential | 2.359410 | 2.349441 | 2.652279 | 2.385200 | 2.301871 |
| Alternating | 2.407188 | 2.396949 | 2.707611 | 2.450097 | 2.358236 |
| GR | 2.407188 | 2.396949 | 2.707611 | 2.450097 | 2.358236 |
| Harmonic | 2.429069 | 2.417545 | 2.732322 | 2.477385 | 2.383898 |

With the April 6 covariance, the nominal exponential advantage over GR persists in all four reductions and when deleting any one of the 22 eligible baselines or 101 time bins in the primary table. Without JC–SM the weighted difference is −0.0220. Keep the earlier unweighted reversal. The exponential result has lower primary loss than GR in 94 of 102 settings. The eight reversals occur in four matched pairs at both resolutions. They involve the screen, angular scale or stellar reference frame. The harmonic result has lower loss in two settings. The alternating and GR calculations agree to within 1.68 × 10⁻⁷ in the primary loss over all 102 settings, as expected from the shared continuum exterior.

The nominal GR image reversal lowers loss by 0.04895, slightly more than the 0.04778 difference between the nominal GR and exponential forecasts. All 102 alternating calculations favour the reversed image on this table. The orientation chosen on April 6 transfers better in only four of 102 exponential calculations. The same observations are being reanalysed. This does not select an exterior. In particular, keep the separate exponential shadow discrepancy with the VLTI calibration.

### Completed orientation check

The [orientation study](orientation.py) fixes the April 6 power solution and compares the orientation from AA–AZ–LM with one chosen by the other 22 April 6 triangles. Their baselines are disjoint from that triangle. They still share the power fit and some stations. Hold the covariance fixed for 2,048 five-minute block resamples and for the deletion checks. Preserve the original sign on ties. Also fit a circular image to April 6 power independently. Transfer all of these choices to each April 7 table without further selection.

The [completed diagnostic](../transfer/radio.md) finds a conflict on April 6. The panel reverses the original sign for all 102 alternating and all 102 GR settings. This improves the primary April 7 transfer in all of them. The original score remains part of the evidence. Both days were already inspected when this follow-up was proposed.

## Scope of the parity claim

The two new simulator replays match the [previous baseline hashes](../parity/baseline.json) exactly. Both have 261 cases and 165 reference passes across all fields. The 52 open targets in each include nonrelativistic work. Of the 41 whole cases carrying a GR or SR label and passing their reference, 33 have direct passes and eight rely on successors. Preserve those distinctions, the original quarter failure and the original Sgr A* counterexample. No entry was promoted by these studies. The positive shell benchmark requires independent assumptions about vacuum shear, pressure and matching. The weak radiative kernel and the delayed mass-ratio rule are still separate assumptions.

## Queue and reproduction

[Study IDs, pinned revisions and final jobs](studies.json) · [Evaluation checksums](digests.json) · [Unified dashboard](https://scheduler.invalid/#studies)

| Study | Jobs | Computation |
|---|---:|---|
| [motion-fit](https://scheduler.invalid/?study=6257f4c83a384109867eeced7ff544ca#studies) | 401 | Optical fits and common held data |
| [motion-draw](https://scheduler.invalid/?study=264cbd9553604ca8aeb6bf9720e7581b#studies) | 385 | Paired resampling |
| [motion-spin](https://scheduler.invalid/?study=af5bca4d202e475a885ac7ab5542479a#studies) | 109 | Shells, Earth and the Double Pulsar |
| [motion-star](https://scheduler.invalid/?study=805137a6a83c45e5b54f02438766c23b#studies) | 37 | Stellar spin feedback |
| [motion-radio](https://scheduler.invalid/?study=98fe463ad91c4fa9b0be091dd2e0725d#studies) | 409 | Stellar orbits and radio comparisons |
| [motion-orientation](https://scheduler.invalid/?study=b5b58a45414c4fb9a5d9974396c1dd84#studies) | 409 | Orientation transfer, including aggregate |

All six studies are complete. All 1,750 packets verified and all six aggregates reproduced. The [new transfer studies](../transfer/README.md) retain the original one-triangle and circular controls.

Run from the root with the worker-compatible numerical environment. The [verifier](verify.py) checks each attempt's checksum, pinned revision, successful receipts, parent list and parameter grid. It repeats each dependent calculation from the returned inputs. Its optional study names select a subset. The first collection of an unpinned evaluation uses the scheduler's transfer checksum. Record its SHA-256 after verification. Omit `--fetch` for offline replay. See the [archived eclipse dependency](vendor/README.md).

```sh
python3 -S -m rip_queue.client studies
python3 -S -m unittest synthesis.relativity.motion.test_rotation
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
build/lunar-rotation/env/bin/python -B -m unittest synthesis.relativity.motion.test_optics synthesis.relativity.motion.test_radio synthesis.relativity.motion.test_white synthesis.relativity.motion.test_orientation
build/lunar-rotation/env/bin/python -B -m synthesis.relativity.motion.verify --fetch motion-fit motion-draw motion-spin motion-star motion-radio motion-orientation
python3 -S -m synthesis.relativity.motion.review
```

All 972 simulator unit tests and the thirteen study tests passed. The ideal and stage-survival measurement and parity commands return 1 for retained discrepancies. The individual GPB, LARES and two-orbit cases pass their prior criteria. The local reports are under [build/motion-parity](../../../build/motion-parity/). Verified job packets are stored under [build/brain-compute/results](../../../build/brain-compute/results/).
