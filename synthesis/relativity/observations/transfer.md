# Testing one binary through different measurements

**17 December 2026 · [Completed J1537 results and receiver investigation](diagnosis.md) · [Observations and source papers](README.md) · [Inputs](data/README.md) · [Study pins](#node-handoff)**

The J1537 pilot gives almost identical predictions for the alternating advance and the GR advance. Both have a tension with apparent orbital decay under one astrometric calibration. Its size depends more on the treatment of distance than on the choice of advance. Keep both models and every original adverse result. The studies are retrospective diagnostics. They earn no new parity credit.

## J1537+1155. Which calibration should travel with the orbit?

Use the two masses, spin and position of one moving pair. The state determines the clock modulation and trajectory. A viewing direction maps it into projected timing parameters. The observer also sees relative acceleration and transverse motion. The distance comes from measured sky positions, independently of orbital decay.

**A documented correction.** [Ding et al. 2021](https://arxiv.org/pdf/2110.10590#page=5) used a Galactic offset of −1.9 ± 0.2 fs/s. The independent field integrations below disagreed with that value. In [MSPSRπ §8.3](https://arxiv.org/pdf/2212.06351#page=18) the authors identify a coding error and replace it with **−5.1 ± 0.4 fs/s**. Their revised transverse correction is +53.3 (+3.8/−3.3) fs/s and intrinsic-to-GR ratio is 0.96 ± 0.02. Retire the earlier correction from physical inference. Preserve both constants for historical sensitivity at the published distance. These estimates reuse the same data. The primary comparison recomputes both corrections from the timing-independent position solution at every sampled distance.

**Direct errors.** The [fit](calibration.py) of the 13 released positions gives proper motions (+1.50642, −25.30575) mas/yr and parallax 1.06090 mas. Reduced χ² is 0.805. Omitting each epoch in turn gives parallaxes from 1.02387 to 1.12768 mas. With the published errors and independent Gaussian coordinates, the covariance is the inverse normal matrix. The [public pmpar source](https://github.com/walterfb/pmpar/blob/9f1281925acb34899f53bdfde82c7650d12d7341/pmpar.cc#L850-L914) doubles the matrix and right-hand side. Taking square roots of the inverse diagonal then reduces each error by √2 without changing the fit. This reproduces the three printed formal errors after rounding. We cannot identify the exact binary used in the paper.

| Convention | Proper motion errors (mas/yr) | Parallax error (mas) | One / two error coverage for parallax |
| --- | --- | --- | --- |
| Inverse normal matrix | 0.03379, 0.06425 | 0.10351 | 68.35% / 95.52% |
| Inverse Hessian of χ² | 0.02390, 0.04543 | 0.07319 | 52.11% / 84.39% |

Coverage uses 131,072 simulated sets of Gaussian errors on the actual schedule. It cannot establish the true instrumental correlations. Use the authors' preferred paired-epoch bootstrap for the primary prediction, retaining both direct conventions and the random-error-only input as controls. Resampling the real paired coordinates 131,072 times gives 16th, 50th and 84th percentiles of 1.00097, 1.07567 and 1.16210 mas, including five nonpositive draws. The timing-prior solution is a separate sensitivity.

**Galactic acceleration.** The [solver](galactic.py) removes the Laplacian of a disk potential 4πG Σ(r) H(z) with H″ equal to the vertical profile, integrates even Legendre multipoles of the residual density inside and outside the field point, then restores the analytic disk force. Subtract the observer's acceleration and project along Galactic longitude 19.84738° and latitude 48.34137°. Use a Galactocentric radius of 8.2749 kpc. At 0.94 kpc with the Sun in the plane the components in fs/s are

| Density model | Radial | Vertical |
| --- | ---: | ---: |
| McMillan 2017 | +0.383 | −5.774 |
| Piffl 2014 | +0.359 | −5.598 |
| BT08 | +0.358 | −4.925 |
| DB98 model 3 | +0.324 | −5.490 |

Checks include a Hernquist sphere and six earlier J1757 comparisons with GalPot (largest column difference below 0.00013 fs/s). The first analytic fixture used the wrong radial dependence for a Plummer density. We corrected the test to a family the parser supports and kept the solver intact. On the 0.25–2.25 kpc grid with 0.025 kpc spacing, changing order 48 to 80 moved a component by at most 0.00140 fs/s. Midpoint interpolation errors sampled at order 80 were below 0.00133 fs/s per component. These are numerical checks. Uncertainties in the Galactic mass distribution are larger.

## One orbit, two ways to infer masses

[The transfer study](j1537.py) conditions on the [DD periastron advance and either the Einstein delay or Shapiro shape](https://arxiv.org/pdf/1402.4836#page=7). Reserve the other, the range, spin precession and apparent orbital decay. Solve the orbit afresh for alternating, exponential, dressed, GR reference and first-order advances. Use the same projected-axis convention, leading clock delay, spin transport, radiation and spin-energy loss assumptions on each side. The nominal DD inversion assigns no drag correction. Six projected spin alternatives are central-value sensitivities only. The 108 stellar cells vary support, density profile and radius.

These are results from the 12 km smooth stress pilot with the clock as input. The score divides prediction minus observation by the combined width on the sides facing each other. Use marginal scores because the full timing covariance is unavailable. The two spin observations overlap.

| Reserved reading | Alternating | GR advance | Measured | Signed score, alternating |
| --- | ---: | ---: | ---: | ---: |
| Shapiro shape | 0.974716 | 0.974716 | 0.9772 ± 0.0016 | −1.54 |
| Range (µs) | 6.62865 | 6.62866 | 6.6 ± 0.2 | +0.14 |
| Spin (°/yr) | 0.51426 | 0.51426 | 0.59 (+0.12/−0.08) | −0.95 |
| Mark IV subset (°/yr) | 0.51426 | 0.51426 | 0.48 (+0.09/−0.07) | +0.38 |
| Apparent decay (fs/s), McMillan | −144.93250 | −144.93296 | −136.6 ± 0.3 | −2.22 |

Reversing the calibration predicts 2063.76 µs for the alternating clock against 2070.8 ± 0.5 µs (−1.54 including prediction uncertainty). Draw the timing inputs as independent Gaussians for this approximation. Of 16,384 paired astrometric draws, five lie outside the force grid, including two nonpositive parallaxes. With the direct Gaussian position fit the McMillan decay score changes to −1.43. With the paired epochs and BT08 it is −1.99. Choosing the most convenient error or Galactic model would hide an important sensitivity.

[The tail study](tails.py) takes the central 95.45% interval of prediction minus a noisy observed derivative directly. With 65,536 paired draws, the McMillan clock pilot gives [−16.1646, −1.0077] fs/s for alternating and [−16.1651, −1.0082] for the GR advance. Counting all eight out-of-grid draws either way gives 1.0895–1.1017% of the alternating trials at or above the observed value. That fraction describes the resampling procedure. It has no calibrated significance for a test of gravity. Compare all epochs, every individual omission, three nearby visit pairs kept together, and Gaussian errors. Each omission is a sensitivity only.

[The height study](height.py) repeats the full samples with the [existing 20.8 pc Solar height control](../../../gravity/compact_binary/strong_fall/moving_shell/stress/spectra/method.md) against the in-plane projection at fixed sky direction. The paired McMillan pilot moves the alternating interval to [−15.9032, −0.7327] fs/s. Inspect all four fields and both mass calibrations before interpreting the sign.

## J1906+0746. A check independent of the precession rate

For rigid antipodal poles and sightline ζ, the main and interpulse impact angles satisfy βₘ = ζ − α and βᵢ = ζ + α − 180°. Their difference **D = 2α − 180°** cancels ζ. This is a necessary condition on the readout even if the sightline changes arbitrarily. [Desvignes et al., methods and Table S2](https://arxiv.org/pdf/1909.06212#page=22) derive these two estimates with separate inflection phase conventions. They are model-dependent summaries of the same profiles.

[The contrast audit](contrasts.py) subtracts each pair of intervals at twice the printed one-sided widths, using the lower interpulse and upper main limit for the lower bound. Of the 47 epochs, 29 have both angles. With all 29, D must be at least 21.1° and at most 20.1°. Uniform expansion would require 2.5263 times the quoted errors. Allowing an additional 0.05° for rounding in every central value and quoted width still leaves a 0.4° gap. The separate receiver intersections are BON 17.3–20.1°, ASP 17.6–20.4° and PUPPI 21.1–22.3°.

**Decision on incompatible measurements.** All five inconsistent pairs involve MJD 56145.1. The other dates are 53571.9, 53653.1, 53752.6, 54281.8 and 54863.6. Removing 56145.1 alone would leave contact at 20.1°. The authors' near-pole phase mask concerns MJD 56500–57000 and leaves this conflict intact. The early BON correction concerns absolute position angle, without a corresponding shift of β. Receiver and observing date change together. No independent evidence singles out a bad measurement. A common reduction bias or a limitation of rigid pole geometry remains possible.

Keep the original contradiction. For the constant-D comparison only, take one **merged measurement** covering the full six-interval envelope [12.9°, 26.1°]. Intersecting with the 23 undisputed intervals gives D in **[20.1°, 21.5°]**, hence α in **[100.05°, 100.75°]**. This weak constraint was constructed after seeing the conflict. It carries no probability interpretation and cannot turn the time-dependent forecasts into passes.

[The forecast](poles.py) retains all 29 main and 47 interpulse estimates. Fit a shared pole angle, tilt and phase with both [conditional timing geometries](https://arxiv.org/pdf/2602.05947#page=5), the two advances with common leading spin transport, free precession and three polynomial sightline controls. Test three time cuts, each omitted receiver and each omitted epoch. Compare printed weights (0.05° for a rounded zero), a 0.1° floor and equal weights. Check convergence and signed errors before ranking. Timing inclinations and companion fractions are conditional central inputs. Shared profiles and timing assumptions limit independence.

The [archive](https://zenodo.org/records/3354349) header audit found BON IQUV and ASP/PUPPI AABBCRCI. A future fit to Q and U should check the basis and signs, apply the early BON 90° position-angle correction before MJD 54500, and reproduce the published phase mask. Compare a common phase with the independently allowed pulse offsets on withheld profiles. The current forecasts stop at Table S2.

## Optical clocks and a distance control

The [PTB daily data](https://doi.org/10.7795/720.20250315) give 3918.114 ± 2.613 m²/s² against the paper's 3918.1 ± 2.6. Geodesy gives 3915.88 ± 0.30. The signed geodesy-minus-clock score is −0.849. Using only the pre-transport local calibration gives 3918.072 ± 2.600 (−0.838). Using only the return calibration gives 3918.174 ± 3.848 (−0.594). All three use the same remote observations.

For the [Tokyo tower](https://www.oit.ac.jp/labs/is/system/shinkai/Papers/2502_OpticalLatticeClockGR.pdf#page=14) and [German Sr/Yb⁺ link](https://arxiv.org/pdf/2611.27588#page=5), set the coefficients of gravity and rotation to one in the [specified geocentric convention](README.md#2-change-how-much-motion-offsets-gravity). The signed scores are −0.154 and −0.921. As a sensitivity, treat campaigns as independent, use the quoted total and measured shift uncertainties, fix the German rotational lever at its central value and bound the tower as vertical. At the middle of that bound, A − 1 ≈ (+1.39 ± 9.11) × 10⁻⁵ and B − 1 ≈ (−4.35 ± 15.56) × 10⁻⁵, correlation +0.892. Two free coefficients reproduce two totals exactly. The stronger check is predicting the readings with the coefficients fixed. Multiple physical descriptions can share this leading response.

[J1757−1854](../action/distance-windows.md) has no distance calibrator within 2° among the 171 NE2025 entries checked. The nearest, NGC 6440 at 2.416°, is 8.25 ± 0.24 kpc away on another plasma path. Keep the existing distance alternatives.

## Node handoff

The four studies contain 325 jobs including their reductions. They entered the shared queue alongside the [four J1757 studies](../action/distance-windows.md). Check for failed or missing cells before interpreting any aggregate. The scheduler verifies evidence when fetching. Every reduction writes `readings.json` with parent hashes.

| Study and jobs | Study ID | Private revision | Evaluation ID |
| --- | --- | --- | --- |
| [j1537-transfer, 109](../../../rip_queue/studies/j1537-transfer.json) | `f39d00bd19c14224a9ded4e484de221d` | `085d4a39fe5bbb449b413cfc217ee19b198db089` | `4b34ae111e98438bb9f60599226578d8` |
| [j1537-tails, 43](../../../rip_queue/studies/j1537-tails.json) | `ea7a7a629e5840f7b42a86b5bc565b15` | `84c57f9017e7105bede2f8f58cd8cbd78843970f` | `512341684c8341988f40008cc204db32` |
| [j1906-poles, 160](../../../rip_queue/studies/j1906-poles.json) | `8bda0fb97d6346d4928fd0a282421da3` | `6ff4a59067b6ed7626d47cba3e44b9dbf2ce59c3` | `77bd0fd6fedb429f8c819ce4b493450c` |
| [j1537-height, 13](../../../rip_queue/studies/j1537-height.json) | `2942a35bd6a448f3b76af52a2066f35c` | `dc368e407e70bba5efe93a1d73c2cc1c1ec40935` | `a6a9c8c388d24524a405424bba7c8c42` |

~~~sh
python3 -S -m rip_queue.client studies
# After the corresponding evaluation completes
python3 -S -m rip_queue.client fetch 4b34ae111e98438bb9f60599226578d8
python3 -S -m rip_queue.client fetch 512341684c8341988f40008cc204db32
python3 -S -m rip_queue.client fetch 77bd0fd6fedb429f8c819ce4b493450c
python3 -S -m rip_queue.client fetch a6a9c8c388d24524a405424bba7c8c42
~~~

The pilot IDs at the respective study revisions are `b048ed3c030d4af89195bde6e78b6c20`, `748409f277b348c3a8b442fd78d61513`, `ca87991c5e8a42768b3cb2eed1cc039e` and `ce9e5ac40c0f495b888e8dd4b8f6e68e`. They are checks on selected cells, outside the 325. For individual evidence use `python3 -S -m rip_queue.client fetch ID`. Receipts live in `build/brain-compute/results/ID.json`.

| Prior checks | Run ID | Private revision |
| --- | --- | --- |
| Positions, clock and sightline | `8b1cffcf9d7d4dde991356fd00a45bdd` | `af9a5e3775d5950243db0c542f19d0ad8037a1c4` |
| Coverage and resampling | `f9d214ae850149779fe9d08505e988f7` | `f28e9f506d38f03d90965b6ac1d291d6170cf32f` |
| Archive headers | `b57bbd79e89b42fca8952cdbf80fbf4d` | `9ee3a4e435252016fe64e763be1bfc55fd4b01a6` |
| Failed analytic fixture | `e3bcae5ef77640848e41e9e13a66d7eb` | `f0e1aedf89207b39be0a468198060292f0e35eb4` |
| Force table and corrected test | `33378019ee9a4f2284662c9a5a4c1659` | `a358c346e152bfe6a570131bb61c6120b57bc36d` |
| Original contrasts | `d6684de6f3654fcaaa9cba3049038c13` | `d2ddf8783319cbb3131a77e77d6584fa811e58ad` |
| Merged contrast and original checks | `6b8ede84f879468ea1241f455f9be048` | `9fec1fa1b422ace5fe750891d1a724125bc0780a` |

The [Brain worker](../../../ansible/README.md#queue-a-whole-study) now rotates equally occupied recipes by last admission so a short check can progress while older studies run. Continuations, per-recipe order and resource limits remain in force. Revision `337cf843c17ce2f12f1bfeb5170085c9d9e06342` passed 27 infrastructure checks on Brain. Satellite workers were unchanged. Keep all physical runs, tests and reductions on the nodes through the shared API.
