# What the first GR and SR parity campaign establishes

**16 December 2026.** The most promising static option is the alternating arrangement of local contacts. Under the assumed material and light rules, its spherical continuum limit matches the Schwarzschild clock and ruler. One orbit can supply both the stellar motion and the later light measurements. The strongest binary option in the original stellar profile lets the mass ratio determine how much stress is delayed. **A single model covering the entire experimental register remains unverified.** These successes concern different physical regimes. We still need a consistent connection between the static and moving sources.

[Protocol and study IDs](README.md) · [Verified results with signed residuals](../../../build/relativity-parity/review.json) · [Evidence hashes](digests.json) · [Reproduction](#reproduction)

## One S2 orbit predicts two types of measurement

The 40 early stellar position pairs and 96 early spectra determine the orbit and instrument corrections. Five later position pairs and 19 later spectra test that same history. The primary statistic asks how often a simulated joint prediction error is at least as large as the measured error. A tail below 0.05 fails. The simulated repetitions quantify uncertainty in the test. They all concern the same star.

| Frozen comparison | Joint tail | 95% simulation interval | Outcome |
|---|---:|---:|---|
| Full exponential, harmonic or Schwarzschild model | 0.5754 | 0.5534–0.5967 | All pass |
| Allow the published position correlation | 0.5517 | 0.5065–0.5944 | All pass |
| Restore the flagged September position with correlation | 0.0259 | 0.0210–0.0309 | All miss |
| Remove clock effects from the spectrum and refit | 0.0107 | 0.0076–0.0141 | Miss |

The intervals condition on the estimated error covariance. Equal tail counts mask small prediction differences. The three complete models give spectral RMS errors near 88.95 km/s. The omission gives 193.75 km/s. It still passes the position test alone at 0.8865 and misses the spectral test at 0.0186. **Orbital refitting cannot absorb the missing spectral clock terms in this comparison.** The test removes the gravitational and motion terms together. It cannot say which mechanism supplies each term.

All eight reference-frame variants pass for each full law. Reversing the samples used for covariance and scoring, and 64 further rearrangements, preserve every decision. The [earlier small-sample September result](../../../gravity/orbits/s2_redshift/centre/results.md#september-and-statistical-stability) therefore has a clearer interpretation.

**Why retain September separately?** [Do et al., supplement §1.2.5](https://arxiv.org/pdf/1907.10731#page=39) identified unusual brightness and possible source confusion independently of this analysis. The primary protocol follows their exclusion. The adverse calculation retains the observation. In a retrospective check, keeping the very same 8,192 simulations and removing only that coordinate pair from scoring gives 0.6229 for all three laws. For GR, the pair contributes 26.20 of the joint squared discrepancy of 52.19 after accounting for the other 29 readings. None of the 4,096 scoring draws reaches its conditional discrepancy. The signed position errors are −1.55 and +2.39 milliarcseconds. This localizes a shared difficulty. It does not prove a specific cause of the excess light.

## Two black holes constrain the same ruler

For a fixed exterior the fractional change of critical diameter relative to Schwarzschild is independent of mass. Apply it unchanged to both Sagittarius A* priors and the [project’s M87 comparison](../../../gravity/compact_binary/strong_fall/moving_shell/observations.md). A common value must lie between **−1.027% and +1.000%** to satisfy these three published-data checks. This intersection uses two 68% intervals for the same Sgr A* image and one conditional central 95% interval for M87. It has no joint confidence level.

| Static exterior | Predicted change | Sgr A* Keck | Sgr A* VLTI | M87 |
|---|---:|---|---|---|
| Exponential clock and ruler | +4.627% | Pass | Miss | Pass |
| Exponential clock and harmonic spatial factor | −1.428% | Pass | Pass | Miss |
| Alternating contacts in the continuum | 0% | Pass | Pass | Pass |
| Schwarzschild reference | 0% | Pass | Pass | Pass |

The scheduler's harmonic pass covered S2 and Sgr A* only. The separate M87 comparison changes the overall verdict. Its shortfall is 0.401 percentage points. The existing sensitivity allowing 1% arbitrary probability mass widens the M87 lower edge to −2.97%, admitting the harmonic prediction. Keep the original result. Emission calibration remains a consequential assumption.

The [alternating arrangement](../../../gravity/spherical_collapse/exchange/README.md) gives a constructive path to static parity. The grouped arrangement instead predicts +3.575%. Establishing the physical reason for the ordering still matters. The matching Schwarzschild expression is an analytic identity in this exterior. Direct integrations at identical initial conditions differ by at most 8.22 × 10⁻⁸ km/s in the spectral forecast. This does not establish a finite moving-source solution or independently verify the assumed matter phase. Mercury ranges and solar deflections here reuse common weak-field coefficients.

## What the radio comparison tells us about the observer

The exact states used in 99 nominal-scale radio calculations give unchanged S2 tail counts when scored against the corresponding simulations. For alternating contacts we use the analytically equivalent GR simulations. The maximum difference from the separate stellar fits is 0.000704 km/s or less in predicted velocities. This verifies consistency of the transfer from one calculation to the other. The radio emission still needs calibration.

April 6 power plus one telescope triangle set the image and its orientation. The primary April 7 comparison uses 10,774 simultaneous products on 27 other triangles sharing no baseline with the training triangle. Each row below uses the same fixed image for both columns. Lower mean squared complex residual is better.

| Law | All reserved products, ×10⁻⁶ | Without triangles using JC–SM, ×10⁻⁶ |
|---|---:|---:|
| Exponential | 17.215 | 1.605 |
| GR | 17.781 | 1.528 |
| Harmonic | 18.116 | 1.502 |

The second column of scores is a post hoc sensitivity. The short [JCMT–SMA baseline on Maunakea](https://iopscience.iop.org/article/10.3847/2041-8213/ac6429) appears in 2,693 products and accounts for 93.56% of the GR squared residual. Leaving it out reverses the order. The alternative CASA reduction also reverses the ordering on the complete sample. The opposite orientation has slightly lower primary loss for all three laws. The April 6 choice rarely transfers better than its reversal across the 102 low-band HOPS settings per law. There is no calibrated radio pass threshold. Keep all triangles and investigate shared station errors and emission variability before assigning any loss difference to gravity.

## One white-dwarf state across different clocks

The J0651 survey requires a period derivative from −9.5225 to −8.4557 in units of 10⁻¹² s/s. The eight later eclipse times allow −10.1720 to −3.5659. The survey interval is entirely inside the eclipse interval. Passing both is useful, but the eight arrivals add no narrower rate constraint here. The separate eleven journal arrivals have a minimum squared discrepancy of 28.47 versus a threshold of 19.68 for any constant derivative. Keep this shared failure.

Of 65,536 Brown-box trials, 23,374 also satisfy both optical calibrations and velocity cuts. With the original common stellar profile, GR reaches the two timing bands in 9,769 of these states. **6,809** allow the mass-ratio return and GR at the same spin. The 97-mode return gives 6,813. These are counts of feasible sampled states. No probability weight or independent detection count is implied. The frozen quarter still fails. Its earlier bounded range of −7.515 to −4.052 misses the survey. Changing the primary stellar profile can restore some quarter-share solutions, so this conclusion depends on the specified material.

A post hoc check of all ten archived [Gemini optical fits](../../../gravity/compact_binary/j0651/secondary/quadrature/README.md) asked whether the unforced best fit already worked. Only the seven-pixel aperture with the recorded centroid exclusion meets every optical cut and admits a common spin. The five-pixel fit uses the same exposures.

| Gemini aperture radius | Fitted secondary speed, km/s | Mass-ratio rule at synchronous spin | GR at synchronous spin | Survey |
|---|---:|---:|---:|---|
| Five pixels, nominal | 310.95 | −7.932 | −8.204 | Both miss |
| Seven pixels | 328.14 | −8.941 | −9.202 | Both pass |

For the latter fit the masses are 0.27190 and 0.51118 solar masses. The shared feedback range is 0.06784 to 1. The candidate and GR give eight-arrival squares 11.92 and 12.55 at synchronous spin, both below 15.51. Including the displaced exposure in the wide reduction misses the Brown primary mass cut. The secondary velocity is inferred photometrically. A fixed 331.1 km/s design speed is hypothetical. The wide result demonstrates feasibility and must not replace the nominal reduction on the strength of the timing agreement.

## The laboratory clock rule

The flat-space proper-rate rule and SR share their prediction. Signed discrepancies in quoted standard errors are −0.64 for the [lithium laser product](https://arxiv.org/pdf/1409.7951#page=4), +0.25 for the [positive muon lifetime](https://www.nature.com/articles/268301a0), −0.31 for the [33 cm clock lift](https://tf.nist.gov/general/pdf/2447.pdf#page=3) and −0.41 for the combined reconstructed kaon lifetime. The kaon reductions already assume relativistic reconstruction. The quadratic truncation fails the lithium test and the example rate floor of 0.05 fails the muon comparison.

The clock job records a real shared discrepancy under the initial reading of [Chou et al., Figure 2](https://tf.nist.gov/general/pdf/2447.pdf#page=2). Six of seven speed points meet the stated rule. The 14.84 m/s point misses. Allowing two pixels makes all seven individually compatible. A single multiplicative speed adjustment still cannot work. That point requires at least 1.048 times its central speed while the 29.66 m/s point allows at most 1.014. The horizontal bars indicate measured spreads. They need not arise from one scale offset. Retain the graph-reading uncertainty and seek tabulated speeds and frequency shifts before revising either clock model.

## Priority for the next comparison

1. **Keep the alternating exterior and the mass-ratio return fixed.** Derive or test their common energy, momentum and clock assumptions for a moving source. Require a single version to reproduce the existing register, including the eight whole-case results previously credited to other mechanisms.
2. **For J0651, select or average the optical reductions using only image quality and withheld flux predictions.** Carry that uncertainty through timing before unblinding any new comparison. Retain both apertures and both centroid choices on identical held cycles.
3. **For the radio data, calibrate the observer before comparing laws.** Estimate covariance and variability on the training day. Keep the full-array loss and report the influence of every short baseline on reserved days.

## Reproduction

All 2,237 unique packets verified against [the pinned graphs](studies.json) and [terminal hashes](digests.json). Brain completed 1,007 jobs, D1 completed 641 and D2 completed 589. The recorded CPU total is 222.0 hours. All 75 dependent calculations reproduced. The 54,272 simulated refits resolved. The review reuses the fitted trajectories. It does not refit the source to the reserved observations.

With the evidence collected as in the [launch instructions](README.md#collection), run from the project root using the numerical environment.

```sh
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
build/lunar-rotation/env/bin/python -B -m synthesis.relativity.parity.review
build/lunar-rotation/env/bin/python -B -m unittest synthesis.relativity.parity.test_review
```

[Verification logic](verify.py) · [Analysis and sensitivity calculations](review.py) · [Full review JSON](../../../build/relativity-parity/review.json)
