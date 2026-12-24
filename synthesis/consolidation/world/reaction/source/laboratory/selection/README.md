# Which atoms reach the Stanford detector?

23 December 2026 · [Original finite-source study](../README.md) · [Measurements and assumptions](protocol.md) · [Node jobs and reproduction](runs.md)

**A centred laser filter leaves the 8.95 cm phase discrepancy in place.** A deliberate change of resonance can recover that pooled reading, but it requires an unmeasured offset and substantial loss of signal. A separate experiment on the same apparatus exposes an earlier failure in the detector calculation. Removing atoms from the interfering pair cannot by itself reproduce the measured drop in contrast under the stated common preparation. Keep the existing gravity calculation and its failures while testing how the missing atoms and light affect the detector.

## Start with the two actual runs

The [2022 experiment](https://par.nsf.gov/servlets/purl/10340035N#page=1) used two clouds of rubidium and a finite tungsten sector. The source-induced phase is the difference of the two changes in fringe angle. The [nine runs](https://doi.org/10.7910/DVN/O9IS7Y) include two at 8.95 cm. The table uses the archive's ×13 scale for the upper narrow channel. Statistical errors are shown with the measurements. The signed residuals in the last columns include each model's independent placement contribution in quadrature. Only the pooled row determines the registered decision.

| 8.95 cm upper | Measured rad | Corrected trajectory +0.355177 | Published midpoint +0.290894 |
|---|---:|---:|---:|
| Run 1 | +0.401289 ± 0.060001 | −0.701 | −1.758 |
| Run 2 | +0.134307 ± 0.050437 | +3.860 | +2.914 |
| Pooled | +0.244850 ± 0.038608 | +2.341 | +1.075 |

An arbitrary shift shared between runs cancels in their difference. Allowing each run two of its own statistical errors still requires their predictions to differ by more than **0.04610 displayed radians**. This applies to both models. It is an interval diagnostic and says nothing about whether the run difference was a fluctuation. The often quoted 3.406 statistical errors assumes independent noise. A run-independent shift can pass the pooled test while leaving the second reading unexplained.

## How selective would the laser have to be?

Let each detected atom carry the phase accumulated by its two paths. Form the complex fringe in each cloud before subtracting angles. Use the same distribution for the source-installed and removed exposures. The [velocity bounds](limits.md) allow different distributions in the two clouds and require no pulse shape. Keep the nominal 24 cm baseline, ideal paths and original error budgets. The table gives conservative exclusions under separate assumptions. The launch width of 2 mm/s does not specify a hard cutoff or the selected mean.

| Free spreading before splitting | Excluded hard support through ± mm/s | Excluded if both positive filters retain at least this fraction of a Gaussian input | Excluded if both coherent amplitudes reach this fraction of incident flux |
|---|---:|---:|---:|
| 0 ms | 4.4375 | 3.38% | 35.0% |
| 380 ms | 3.15625 | 14.4% | 49.2% |
| 1 s sensitivity | 2.15625 | 34.8% | 72.5% |

With 380 ms of prior drift, even the most favourable mixture within ±3 mm/s gives at least +0.340014 rad. The pooled acceptance interval ends at +0.339096. The second run's own two-combined-error interval ends at +0.248742. Even ±16 mm/s leaves at least +0.261006 under positive selection. For changing filters and one arbitrary common shift, ±4.65625 mm/s is still too narrow to span the repeat discrepancy. The Gaussian statements assume 2 mm/s input standard deviation. Less transmission can evade an exclusion. It does not imply a successful prediction. [Bounds and two resolutions](bounds_results.json)

## Propagate the pulses and keep the other measurements

The [pulse study](pulse.md) uses the reported recoil transitions with earlier [dual-cloud selectors](https://arxiv.org/pdf/1610.03832#page=2) and the [single-cloud sequence in §3.3.2](https://purl.stanford.edu/sr449qv1699) as conditional inputs. Neither archived release gives the 2022 time and frequency logs. The model resolves finite-duration transition amplitudes, keeping the previous gravity trajectories and ideal narrow steering. No per-run offset is fitted.

All 12 centred settings retain 21 of the 24 pooled comparisons, including every wide reading. The upper 8.95 cm residual stays between +2.3396 and +2.3413 combined errors. The 4.31 cm upper and beyond-deflection failures remain. The original authors' model passes 22 of 24. The old incoming drift, the 5 mm shared placement exclusions and the −0.276 cm wide control remain in the [earlier register](../../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/timing/README.md).

| Example using the two 200 µs selectors and 380 ms drift | Centred | Common −4 mm/s resonance shift |
|---|---:|---:|
| 8.95 cm upper phase in displayed rad | +0.355174 | +0.335013 |
| 8.95 cm upper pull | +2.341 | +1.913 |
| 4.31 cm upper pull | +2.684 | +1.858 |
| 4.31 cm beyond-deflection pull | −3.383 | −2.966 |
| Narrow fringe information per incident atom, ideal maximum 1 | 0.11234 | 0.01559 |
| Approximate minimum total incident atoms for 12 mrad single-shot precision | 247,262 | 1,781,578 |

Seven of 108 settings recover all 22 reference successes with both fixed and recalculated placement errors. Every one requires the same deliberately imposed −4 mm/s offset in both clouds. None recovers all 24. One of the seven also fails the population preparation below. For the other six, even perfect detection with independent atoms needs roughly 1.33 to 1.83 million total incident atoms for the [reported narrow resolution](https://www.science.org/doi/suppl/10.1126/science.abl7152/suppl_file/science.abl7152_sm.pdf#page=3). There is no independent 2022 count ceiling here. The [information bound](count.md) does not exclude those cases experimentally. [All 108 comparisons](pulse_results.json) · [Launch counts](count_results.json)

The [2023 occupation experiment](https://arxiv.org/pdf/2209.02214#page=5) imposes an additional check. At 25% and 75% versus the same balanced reading the observed changes are +0.010996 and −0.024340 rad. For all feasible tested preparations the predicted changes are smaller than 0.00000025 rad. The worst joint χ² is 2.188 or less, close to the fixed-phase reference at 2.1874 and below 5.9915. Twenty-four biased settings with ideal braking cannot produce all three specified populations on the tested pulse branch. At ±4 mm/s in that control, even the minimum fast-path population exceeds 50.7%. A phase comparison requiring an unreachable input receives no credit. Keep the possible overlap of the balanced reading with the first 4.31 cm run.

## An independent failure of the detector model

The [earlier Stanford experiment, Fig. 3.5](https://purl.stanford.edu/sr449qv1699) recorded both surviving atom number N, normalized at two recoils, and peak fringe contrast C. Under a common preparation, suppose extra pulses can remove atoms according to any velocity rule while preserving each survivor's fringe, up to a common phase at the peak. Then **Nₙ(1−Cₙ) ≤ s N₂(1−C₂)**. Here s is an upper bound on the survival of a given atom from the independent spontaneous-emission loss. The proof also works with s = 1. [Derivation, assumptions and possible violations](count.md) · [Figure extraction](extraction.md)

| Recoils | Count ± one error | Printed count curve | Peak contrast | Model count at illustrative 2 mm/s input | Model contrast |
|---|---:|---:|---:|---:|---:|
| 2 | 1.000 ± 0.160 | 1.000 | 0.970 ± 0.020 | 1.000 | 0.99995 |
| 16 | 0.589 ± 0.118 | 0.643 | 0.680 ± 0.030 | 0.675 | 0.99998 |
| 30 | 0.271 ± 0.063 | 0.414 | 0.620 ± 0.035 | 0.484 | 0.99999 |
| 60 | 0.174 ± 0.021 | 0.161 | 0.290 ± 0.035 | 0.261 | 0.99999 |
| 90 | 0.0663 ± 0.0100 | 0.0626 | 0.285 ± 0.040 | 0.150 | 1.00000 |

Allow every measurement to move by two errors in the favourable direction including the normalization bar and figure-reading provisions. Take the longest two-error emission scale of 95 recoils. At 60 recoils the observed left side is at least 0.08367. The excess over the largest allowed right side is at least 0.03255, requiring **at least 0.248 additional loss of contrast** among survivors or a violation of the common-preparation assumptions. At 16 recoils the lower bound is 0.0266. Neither 30 nor 90 gives that exclusion under these allowances. With no emission constraint and exact normalization the 16 and 60 bounds are 0.0558 and 0.0966. Relaxing both normalization and emission removes that last exclusion. This is a joint interval argument. There is no confidence level assigned to the rectangle.

The 90-recoil record gives the clearest separate test of the pulse implementation. The observed coherence time is 5.876 ± 0.741 µs. The printed reference gives 6.900 µs. For all six input widths the pulse calculation gives 9.016 to 10.568 µs. Even the strongest two-error emission loss leaves the calculated count at least 0.0107 above the generous two-error upper reading. The printed count curve passes there. At 30 recoils the central printed count curve itself misses by +2.27 measurement errors. Keep that discrepancy separate. These checks use the measured earlier pulse settings. They do not determine the pulse sequence or the background level of either tungsten run. [First resolution and adverse cases](count_results.json) · [Independent refinements](refine_results.json)

The initial 0.0960 µs change in the timing calculation exceeded the 0.08 µs numerical criterion. Doubling the pulse slices to 384 and halving the velocity spacing reduced the maximum change to 0.0241 µs or less, and below 0.00228 µs at the three measured orders. The pulse slicing accounts for the change. The largest count change was 0.0000127 or less. These are resolution comparisons. The algebraic contrast inequality uses the measured counts directly and is independent of these integrations.

## Decision

The [camera study](camera/README.md) now follows missed transfers and scattered atoms into finite windows. Even the intended pair produces too many counts at 90 recoils under the common preparation and published normalization. The laser spectrum control independently rejects unchanged contrast. The actual window masks and any signed phase from the optical field remain open.

Keep the 8.95 cm result open. Use the independent 44-pulse transfer measurement to constrain the surviving pair. Check the observed high-order counts, contrasts and coherence times before transferring an optical correction to tungsten. In particular test unequal arm losses, phase dispersion and the independently measured off-peak background. A phase-independent background can reduce contrast without moving the phase. Any proposed explanation of the tungsten residual must predict the signed phase change as well.

The [registered replay](regression.json) passed all 976 unit tests. Both preparations retain 8,926 readings and 55 open priority targets. Neither the registered prediction nor the published preview changed.
