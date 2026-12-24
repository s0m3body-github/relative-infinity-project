# Which clocks agree after the environment changes?

**Completed follow-up.** The [32× whole-ring, 128× detector and calibrated results](common_findings.md) supersede the interim collection status below. [Paper II](reciprocal_geometry.md) compares the original exponential probe with a common scaling of the potential and matter and tests the source at the scalar minimum.

24 December 2026 · [Private paper](extended_clocks.md) · [Frozen predictions](scale_forecast.md) · [Job records](runs.md#clock-geometry-and-reciprocal-scaling)

Two questions give different rankings of the clocks. In their own static fields the high-angle clock and its 0.60 reference have a much larger relative bias than the original pair. Put the clocks in a common field, calibrate them together and then change the uniform background. The same high-angle pair has the smaller change in the reading. This result can be traced to two separate terms in the spatial response.

## 1. Predicting where the clocks agree

The earlier spectral solve had a numerical floor near the predicted eighth-order signal. The [new shooting calculation](clock_digits.md) propagates two homogeneous solutions and one driven solution using decimal series. The first implementation truncated the polynomial matrix at the lower degree of one numerator and failed before returning numerical data. We [retained the exception](clock_digits_first_error.json), padded the missing zero terms and tested the degree. All 160 replacement trials and five checks completed. The [records](clock_digits_results.json) include 52 and 72 significant digits and separate refinement controls.

For the implicitly matched angle \(1.29877495383752768\ldots\) and the supplied decimal path the signed fractional responses per unit log mass are

| k | Tangent | Corrected | Author's predicted magnitude | Change on joint refinement |
|---:|---:|---:|---:|---:|
| 0.08 | −7.03573e−7 | +8.31277e−11 | 8.31e−11 already observed | 2.26e−26 |
| 0.04 | −1.09193e−8 | +2.80980e−13 | 3.25e−13 | 9.75e−26 |
| 0.02 | −1.70328e−10 | +1.05515e−15 | 1.27e−15 | 3.97e−25 |
| 0.01 | −2.66026e−12 | +4.08252e−18 | 4.95e−18 | 1.60e−24 |

The coefficient estimated from 0.08 contains higher-order effects. The apparent fourth slope coefficient is +0.00254849 there, close to the estimated absolute 0.00257. Interpolating the independent roots in squared k gives +0.002108015 near zero. The result changes little from a five-point to a six-point extrapolation. At 0.01 the rounded angle 1.29877495384 leaves +1.07088e−15 on the same curved path. At 0.0025 even the implicitly matched angle with the printed slope constants fails the original refinement criterion. More working digits cannot correct rounded physical inputs.

### Test at five new wavelengths

Fix the first three slope coefficients from the [first panel](clock_digits_results.json) before using any of the five new k values. The [new study](clock_path_order.md) uses up to 92 significant digits. The values below are successive ratios of absolute response on halving k for the matched pair.

| Initial k | Through \(r_2\) | Through \(r_4\) | Replacing \(r_4\) by +0.00257 |
|---:|---:|---:|---:|
| 0.0600 | 278.855 | 1026.745 | 137.460 |
| 0.0300 | 261.824 | 1024.687 | 229.519 |
| 0.0150 | 257.463 | 1024.172 | 249.552 |
| 0.0075 | 256.366 | 1024.043 | 254.398 |

At 0.00375 the three signed results are +1.5910e−21, +7.3123e−25 and −3.4778e−22. The refinement change on the smallest result is 3.00e−37. These are numerical changes, with no rigorous enclosure of continuum error. The [independent inputs](clock_path_order_results.json) support eighth and tenth order in this range. The path coefficients are inferred from this same mathematical model. They describe a controlled, pair-specific cancellation for a linear standing-wave drive. They carry no claim of general immunity to driving or experimental precision.

## 2. Same curvature at the central event

For temporal \(A(\cos kt-1)\) and spatial \(A(1-\cos kx)\) log masses, the central mass and scalar curvature agree exactly at the origin. Use the forced linear solution for the first and the stationary solution for the second. The two measurements below give the differential B-minus-A rate per unit A, with the shared offset removed.

| Pair at k = 0.0025 | Temporal | Spatial | Difference divided by k⁴ |
|---|---:|---:|---:|
| Ordinary | +2.9602702e−6 | +2.9588546e−6 | 36.2386 |
| Matched | +1.5247006e−9 | −1.0782785e−10 | 41.7927 |

At k = 0.005 the last column was 36.2596 and 41.8146. The ordinary pair shares the leading curvature response across these drives. Matching K removes it, exposing even a change of sign between the two preparations. Equal curvature at one event does not determine higher derivatives or internal excitation. This comparison tests linear response. The local ratio and the externally normalized rate differ by the central factor m in the [geometric argument](extended_clocks.md#1-which-time-does-the-instrument-measure).

## 3. What an isolated instrument measures in its own field

The [reciprocal study](log_dressing.md) has \(m=\exp(b+h)\) and couples the field to \(m\rho\). The previous implementation had \(1+b+h\) and source \(\rho\). We chose a quadratic restoring potential and an initial \(\alpha=g/c_s^2=10^{-3}\pi/96\) for the numerical comparisons. Direct quadrature of both proposed source integrals agrees with the formulas for each of the three angles to the displayed precision of the [stored moments](log_dressing_results.json). In the derivative test the positive gap is held fixed before taking the coupling derivative. The local response is the derivative of \(\log[\omega/(m(0)\cos a)]\) with respect to \(\alpha\).

| Angle or pair | Predicted gap-zero coefficient | Solved at 64× range |
|---|---:|---:|
| 0.60 | −0.5001521 | −0.4993038 |
| 0.85 | −0.6837460 | −0.6829805 |
| 1.29877495384 | −2.2592148 | −2.2577668 |
| Ordinary difference | −0.1835939 | −0.1836766 |
| Matched difference | −1.7590627 | −1.7584630 |

The ratio is 9.57369. The independently predicted first gap correction leaves single-clock discrepancies below \(10^{-6}\) in these coefficients. This experiment compares separate fields and assumes access to each central mass. Without that division the raw response includes a large common rescaling within each object.

## 4. A common field after calibration

Let both species source h together. Compare the log frequency ratio at b = 0.1 with the ratio at b = 0. This cancels the shared central mass directly. It also removes a constant bias in the rate ratio. On path B both \(\alpha\) and the gap decrease as \(1/s\), with circumference \(384s\). The signed changes below are dimensionless. The mean is for the ordinary shared field at b = 0.

| s | Mean scalar | Ordinary change | Matched change |
|---:|---:|---:|---:|
| 1 | −0.000417798 | +1.0404e−7 | −2.4768e−8 |
| 4 | −0.000417779 | +7.5503e−9 | −4.2202e−10 |
| 16 | −0.000417775 | +4.8988e−10 | −6.7417e−12 |
| 32 | −0.000417774 | +1.2324e−10 | −8.4592e−13 |
| 64 | −0.000417774 | +3.0905e−11 | −1.0564e−13 |

The last halving factors are 3.988 and 8.008. The latest order changes are 8.28e−17 and 2.04e−17 respectively. With twice the circumference at 64×, the corresponding changes between environments are +3.09050e−11 and −1.05770e−13. This changes the mean field because the total charge is held fixed.

**Why the second cancellation occurs.** In units of the central mass, the unscreened local part of the one-dimensional field gives a constant per unit coupling. Calibration removes this term. The next term is proportional to the second spatial moment of the *difference* between clock responses times the **same total source**. This vanishes for equal K. The next term involves a cubic distance integral. Along B the two surviving orders are therefore \(\alpha\mu\) and \(\alpha\mu^2\) at first order in the coupling. [Derivation and independent integration](shared_shift.md)

The [weak calculation](shared_shift_results.json) was proposed after inspecting the nonlinear trends. At 64× the cubic term alone gives −9.3050e−14 for the matched pair. Including the fourth moment gives −9.29003e−14. Independently differentiating the stationary equations gives −9.29006e−14. The finite-coupling result leaves a further −1.274e−14, larger than the tested numerical changes. There is no uniform remainder theorem for the simultaneous limit.

**The three paths answer different questions.** On the same ring and ordinary composition at 64× the means are −0.0231763, −0.000417774 and −0.000006545 for A, B and C respectively. The mean obeys \(\langle h\rangle=-\alpha S/(\mu^2 L)\) exactly. If the integrated source tends to a finite nonzero value, B has a finite mean. An increasing mean magnitude on A can change the source itself. This is a stationary example of finite field strength with declining calibrated clock differences along a sequence of models. It is not a fixed-parameter cosmology.

## 5. Mechanical cost of changing the interaction

For an external b entering the material exponential alone, \(S=\partial_b E=\int m\rho\). With \(G=2E_{\rm gradient}\), \(U=2E_{\rm potential}\), and signed boundary contribution B, [integrated stress and translational momentum](log_dressing.md) give
\[
 M-S=U+(c_s^{-2}-1)G+2B.
\]
At \(c_s^2=1/2\) the isolated excess is positive for a nontrivial field. The independent single-clock \(S/M\) values on path B at 64× are 0.9988743, 0.9985029 and 0.9980818. The earlier additive control retains its isolated equality. The new comparison evaluates the derivative of momentum at rest on a regular branch. An externally sourced wave, a centroid acceleration and a signal-defined trajectory require additional protocols.

## 6. Closed pulse shapes

The [127-job refinement](memory_limit_results.json) and [normalization](clock_path_order_results.json) use elapsed A minus B and the late mean 256 to 512 units after switch-off. The two smooth zero-area shapes have equal first-derivative norms. The table gives results at T = 4096.

| Shape | Ordinary \(T\Phi/(A^2\int f'^2)\) | Matched \(T^3\Phi/(A^2\int f''^2)\) | Matched suppression from T = 2048 |
|---|---:|---:|---:|
| p = 3 | 0.48015 | 163.717 | 8.068 |
| p = 4 | 0.48360 | 163.947 | 8.101 |
| Older oscillating | 0.47536 | 167.395 | 8.045 |
| Single hump | 0.47786 | 2174.41 | 5.592 |

The ordinary target is +0.473431. The matched normalized results for the two smoother pulses were 165.105 and 166.013 at T = 2048. Their separation decreases. At T = 4096 the last spatial mesh changes are 0.179 and 0.076 in normalized units. The apparent remaining separation is comparable to those changes. The single hump retains strong endpoint and recovery sensitivity. This evidence supports a derivative expansion for the smoother shapes and leaves the general pulse claim open.

## 7. Moving clocks

The [original whole-ring comparison](replay_findings.md) and [finite-region replay](scale_replay.md) use the previously derived prescribed history. The [autonomous release](log_release.md) starts from a displaced reciprocal field and applies no subsequent drive. A homogeneous free oscillation can produce a large signal in the absence of matter feedback. Its control is essential before attributing any change in radar range to the source. [Scheduled tests, controls and status](runs.md#clock-geometry-and-reciprocal-scaling)

### A check using signed histories

The [whole-ring records](signed_interim.json) give an RMS of 0.45373 ppm at 16×. The [completed 32× comparison](signed_full.json) gives 0.10882 ppm. The [independent detector records](scale_interim_initial.json) below use 24 cells per unit on a 96-unit periodic region with an independently regenerated scalar history. This changes the time taken for radiation to return. The predictions refer to the original operation with adequate resolution, so these rows are checks of scale and sign with a different numerical boundary.

| Stretch | Ordinary forecast, ppm | Ordinary RMS, ppm | Matched RMS, ppm | Matched suppression | Radar growth |
|---:|---:|---:|---:|---:|---:|
| 8 | — | 1.67152 | 0.226286 | — | 2.11786% |
| 16 | 0.454 previously observed | 0.45257 | 0.034062 | 6.64 | 2.11780% |
| 32 | 0.1135 | 0.10778 | 0.004636 | 7.35 | 2.11778% |
| 64 | 0.0284 | 0.02730 | 0.000723 | 6.42 | 2.11778% |

![Ordinary clock histories after multiplying by the square of stretch](scale_ordinary.svg)

The ordinary signed histories have no sign changes between consecutive scales. Their relative RMS differences after multiplying by s² fall from 19.72% to 11.52% and 4.61%. The normalized inner product reaches 0.99904. The 64× spectral and arrival ratios increase by 0.29252% and 0.31110%. At 32× doubling the detector region moves the ordinary RMS to 0.10910 ppm and at 64× to 0.02754 ppm.

![Matched clock histories after multiplying by the fourth power of stretch](scale_matched.svg)

The matched histories do not collapse. Between 32× and 64× twelve intervals change sign. The normalized inner product is only 0.412. Doubling the detector region changes the signed 64× history by 0.000586 ppm RMS, comparable with the whole effect. The longer region gives 0.000366 ppm RMS. This experiment fails to reproduce the predicted factor 16. It leaves the intrinsic matched scaling unresolved because the preparation and radiation returns have not been separated. The exact harmonic result requires a forced solution free of other modes.

The original score rejected distinct floating-point source times. Across the completed subset the timestamp difference reached 4.61e−12 source units. Assuming an interpolated phase speed of at most 2, the budget for moving the second clock's interval boundaries is below 9e−6 ppm. All raw phase increments are unchanged. The separate [five-test verification](scale_interim_check.json) also fixes an incompatible synthetic test grid. The [earlier failures](runs.md#clock-geometry-and-reciprocal-scaling) remain in the record.

### Early autonomous controls

The same interim comparison contains 72 trajectories on three meshes, with clocks calibrated by their own reference cycles. For the ordinary pair on path B the following values use second-order extrapolation. The no-source column keeps the freely oscillating homogeneous scalar. The difference is a dimensionless fraction of the original radar range.

| Scale | Reciprocal growth | No-source growth | Difference | Clock RMS in ppm | RMS separation between extrapolations in ppm |
|---:|---:|---:|---:|---:|---:|
| 1 | 6.62750% | 6.62503% | +0.00002470 | 63.29 | 0.137 |
| 2 | 6.63259% | 6.62993% | +0.00002667 | 8.70 | 0.165 |
| 4 | 6.63388% | 6.63112% | +0.00002754 | 2.39 | 0.097 |

Removing the matter source leaves nearly the entire radar effect. The small excess over free evolution survives these refinements, but both the initial distortion and the subsequent forcing depend on the source. At 4× the matched pair's 0.626 ppm estimate has a 2.90 ppm separation between extrapolations. We withhold a claim of improved autonomous clock agreement. The free displacement, interaction, signal and choice of numerical region all need separate controls.

The [simulator regression](scale_regression.json) passed 980 tests. Of 261 registered cases in each preparation, 132 pass for both models and 33 pass only for the calibrated reference. This research branch changes none of those scores.
