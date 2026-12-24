# Which errors survive refinement?

**15 December 2026.** The four [scheduled studies](runs.md) completed 1,141 jobs across Brain, D1 and D2. The last evaluation finished at 23:01 UTC. The three field studies passed their frozen numerical criteria. The receiver study returned a diagnostic. Its clean common-offset check passed, and the independent clock delays expose a limit on inference.

The [first production study](results.md) still scores 59/96 at 512³. Using the original update at 768³, all 96 now meet the same five-detector 1% criterion. The 37 previous misses clear the threshold and all 59 earlier passes remain. The worst error reached **0.76745%**, close to the forecast of 0.768%. This supports the numerical explanation for the earlier misses.

## Compare the same physical cases

The [spatial tests](spatial.md) compare peak discrepancies over the complete record against a continuum prediction conditional on each simulated emitter history. The table holds the Courant factor at 1/4 across all four methods. Each row has 48 physical configurations. The last column hides the emitter history and lets each scalar speed fit its own delay between clocks.

| Grid and spatial update | All five below 1% | Worst discrepancy | Free-delay choices correct out of 48 |
|---|---:|---:|---:|
| Original 512³ | 28 | 1.729% | 28 |
| Original 768³ | 48 | 0.767% | 31 |
| Balanced 512³ | 48 | 0.381% | 35 |
| Fourth order 512³ | 48 | 0.183% | 48 |

The fourth-order spatial update at 1/8 also gave 48/48 correct free-delay choices with a worst field discrepancy of 0.168%. Both balanced steps together recovered all 37 earlier misses with no lost passes. All 192 finest spatial runs favoured delayed over instantaneous propagation on every sensor. Two synchronized clocks selected the correct scalar speed in all 192 from the two choices, c and 0.8c. The free-delay column shows why a 1% field error by itself is insufficient to guarantee correct inference. For subsequent tests use fourth-order space at 1/4 as the working reference and retain the other rules as controls.

## Two instruments at one site can disagree about timing

The [receiver study](instruments.md) uses three prescribed source histories, both source shapes, two support choices and a narrower three-speed comparison. The following counts are at 1,024 samples per time unit. Each row contains 6,144 records per true speed, with the same offsets and noise draws reused across conditions. Electric calibration uses both electric records to fix one offset before either clock is scored.

| Timing and noise | Assuming aligned clocks | Electric calibration |
|---|---:|---:|
| Shared offset, clean | 9,104 / 18,432 | 18,432 / 18,432 |
| Shared offset, 1% RMS noise | 9,135 / 18,432 | 18,432 / 18,432 |
| Shared offset, 2.5% RMS noise | 9,055 / 18,432 | 17,703 / 18,432 |
| Clock alone late by 1/256, clean | 9,140 / 18,432 | 18,432 / 18,432 |
| Clock alone late by 1/128, clean | 9,087 / 18,432 | 12,288 / 18,432 |
| Clock alone late by 1/64, clean | 9,131 / 18,432 | 6,144 / 18,432 |

At 256 samples per unit the clean shared-offset result also recovered every case. The calibrated 1% and 2.5% noise counts there were 18,425 and 16,926. At finer sampling the separate gain and drift controls passed in clean conditions. Extra latency caused a systematic bias in the same direction at both samplings. With 1/128 added only to the far clock, **all 6,144 light-speed records at each sampling were classified as 0.9c**. Subtracting 1/128 instead made all 6,144 cases at 0.9c look like light speed. At ±1/32 the early shift always selected c and the late shift always selected 0.8c in clean conditions.

The dimensionless flight times between radii are 0.12132, 0.13480 and 0.15165 for c, 0.9c and 0.8c. A delay of 1/128 exceeds half the smallest separation. This explains the direction of the bias, although the actual comparison uses whole waveforms. The observed cutoffs depend on geometry, profiles and the chosen speeds.

**Next discriminator.** Repeat with the same instruments at two known separations. For fixed channel latency $b$, the clock lag relative to light is $L(d)=d(1/v-1/c)+b$ after accounting for the dipole shape. The difference $L(d_2)-L(d_1)$ removes a constant $b$. Reserve a third separation to test this prediction. Changing delays or a different radiation pattern can break the cancellation, so repeat with exchanged instruments and independent latency calibration. This proposal is untested.

## Motion of the support

The flexible-support experiment includes 144 flexible and 16 rigid cases at 512³, matched at 256³. All 160 finest cases meet the 1% criterion. The worst error is 0.3511%. All 160 also choose the simulated speed with or without a free delay in the two-speed test. Support motion can strongly change the waveform while preserving that speed comparison.

| Mechanical coupling | Median axial clock change from the rigid run | Median direct effect of the second displacement |
|---|---:|---:|
| −1 | 103.82% | 22.24% |
| 0 | 0.091% | 0.091% |
| +1 | 124.33% | 18.98% |

The middle column takes the largest absolute difference at 65 common times divided by the peak rate perturbation in the rigid run. Values above 100% can occur when the two waveforms differ in phase. They do not refer to a clock's total rate. The last column holds the core history fixed and removes only the second source in the continuum integral, using the full flexible peak for normalization. The columns have different denominators. Their difference cannot be interpreted as a feedback fraction. The large effects require the assumed spring coupling within these trials. The field alone produces a much smaller change.

As a further numerical check, form the flexible-minus-rigid axial trace before comparing 256³ with 512³. Across the 144 pairs, the largest change in that difference on the 65 shared times was at most 0.505% of its own fine-grid peak. This checks stability of the contrast, including the small field-only response. An error bound on the physical effect would also require an independently calibrated material model.

## Scope and verification

These are synthetic checks in a linear Maxwell and scalar wave model. They test numerical propagation and what an observer can infer under a specified geometry. They supply no measured gravitational propagation speed, material coupling or preferred global time. Keep the [binary radiation exclusion](../../../../../gravity/compact_binary/strong_fall/moving_shell/kick/README.md) and the original numerical misses.

Use the [collection instructions](runs.md) to fetch all four studies. From the project root, run

~~~sh
OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 build/lunar-rotation/env/bin/python -B -m foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse.verify
~~~

The [verification script](verify.py) follows SHA-256 digests from the four final packets, checks the pinned revisions and completed step receipts, and reproduces the reductions from the saved data. It evaluates each field trace against the original continuum and instantaneous routines at the recorded motion. It reuses the saved receiver scores without generating new noise. The four final reductions matched exactly using the archived inputs. Recomputing the supplemental fixed-motion support contrast locally differed by at most 3.34 × 10⁻¹⁵ in peak-normalized units. The verifier allows 10⁻¹³ for this quantity only when comparing panel outputs. The replay of the original 65 archived samples per channel gave maximum absolute differences of 4.44 × 10⁻¹⁶ or less at 64³ and 8.26 × 10⁻¹⁵ or less at 512³.

[Receiver scores](../../../../../build/field-and-observer/followup/receivers-verified.json) · [Refinement](../../../../../build/field-and-observer/followup/refinement-verified.json) · [Spatial rules](../../../../../build/field-and-observer/followup/spatial-verified.json) · [Moving support](../../../../../build/field-and-observer/followup/support-verified.json) · [Matched support differences](../../../../../build/field-and-observer/followup/support-contrast.csv)
