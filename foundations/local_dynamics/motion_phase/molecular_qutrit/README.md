# When do two measured coherences fix the third?

Each of the three pairs of levels can carry a distinct coherence. If two are measured, positivity alone confines the third to an exactly calculable disk in the complex plane. **One fully coherent pair can shrink that disk to a point, even when the whole spin state is mixed.** This removes two real variables in a definite physical regime. Away from that regime the radius gives the price of the simplification in units of measured coherence.

We tested the rule on two radiofrequency sequences designed to produce the same three-level Fourier output. Each sequence measured a coherence that the other missed. Eight of the ten cross-sequence measurements fall inside the predicted disks at the reported means. A harder condition is that *all* readings from the two sequences must admit a single normalized state. Four of the five preparations meet that condition within simultaneous repeat-error allowances. The fifth fails on a population difference measured directly by both sequences. [Rubín-Osanz et al., Nature Communications](https://doi.org/10.1038/s41467-026-72390-z) · [Experimental archive](https://doi.org/10.5281/zenodo.18741561)

## The finite simplification

Write pⱼ for the three populations and zᵢⱼ = ρᵢⱼ for the coherences, with zⱼᵢ the complex conjugate of zᵢⱼ. Suppose the observed pairs meet at level j, and pⱼ > 0. Eliminating that level from the Hermitian density matrix leaves a two-by-two Schur complement. Its positivity requires nonnegative populations, |zᵢⱼ|² ≤ pᵢpⱼ, |zⱼₖ|² ≤ pⱼpₖ and

    |zᵢₖ − c|² ≤ R²
    c = zᵢⱼ zⱼₖ / pⱼ
    R² = (pᵢpⱼ − |zᵢⱼ|²)(pⱼpₖ − |zⱼₖ|²) / pⱼ².

Every point in this disk is an allowed completion. Either vanishing factor fixes the missing complex number exactly. For example take populations (1/4, 1/4, 1/2), z₀₁ = 1/4 and z₁₂ = i/8. Then z₀₂ = i/8 exactly, although the 1–2 principal minor is positive and the state is mixed. If pⱼ vanishes, both incident coherences vanish and the missing pair can range over |zᵢₖ|² ≤ pᵢpₖ. These cases are checked with rational arithmetic. [Finite implementation](completion.py) · [Regression tests](../../../../simulator/test_molecular_qutrit.py)

The centre c uniquely minimizes the largest possible complex prediction error for a valid disk. It also maximizes the determinant at fixed measured entries. Positivity gives no preference for c as the actual physical value. Single-shot probabilities for a balanced probe (|i⟩ + exp(iφ)|k⟩)/√2 vary by at most R from the centre forecast at fixed populations. This supplies a measurement-dependent criterion for dropping that coherence. The rank-one phase relation and its mixed-state extension follow from standard quantum positivity. A Hajduch budget would still have to explain why an interaction prepares a sufficiently small disk.

## How the two forecasts use the archive

Rubín-Osanz and colleagues selected three levels of a 12-level ytterbium molecular spin system at 1.4 K and 0.2 T. A radiofrequency coil addressed the 333.0 and 359.9 MHz transitions. The measured observable is an ensemble echo integral. Subtracting the stationary identity contribution and calibrating against thermal and initialized echoes gives a unit-trace **pseudo-pure** density matrix. Positivity of this effective state is an assumption of our comparison. Its entries are normalized signal units. The bulk thermal spin has a large identity background. The sample and readout differ from the earlier diamond experiment. A separate diamond experiment demonstrates phase-sensitive three-level tomography for one prepared state, without providing the route comparison studied here. [Molecular apparatus and normalization](https://doi.org/10.1038/s41467-026-72390-z) · [Xing et al., diamond tomography, Fig. 4](https://doi.org/10.1038/s41598-017-02424-6)

We used all three basis inputs and both superpositions, (|0⟩−i|1⟩)/√2 and (|1⟩−i|2⟩)/√2. The two refocusing sequences reach the readout immediately before different final swaps. The authors' final logical frame permutes A's populations as (1,0,2) and B's as (0,2,1). Its measured complex entries obey

    z₀₁(A) = conjugate(raw₀₁(A))       z₀₂(A) = −i raw₁₂(A)
    z₁₂(B) = conjugate(raw₁₂(B))       z₀₂(B) = +i raw₀₁(B).

We kept the two measurements of z₀₂ and the populations separate. Route A alone predicts B's z₁₂. Route B alone predicts A's z₀₁. The nine-pulse sequence without refocusing measured all three coherences for each of the three basis inputs. We withheld each complete complex pair in turn. The three holdouts per input reuse some readings. Both real and imaginary echoes of each target were excluded from its prediction. The molecular experiment tests a common *logical* output through known readout rotations. There was no additional identical physical gate following two independently verified, fully matched preparations.

| Input | A predicts B, distance / radius | B predicts A, distance / radius |
| --- | ---: | ---: |
| 0 | 0.204 / no physical disk | 0.163 / 0.151 |
| 1 | 0.080 / 0.148 | 0.109 / 0.173 |
| 2 | 0.097 / 0.137 | 0.144 / 0.177 |
| 0−i1 | 0.001 / 0.093 | 0.328 / 0.402 |
| 1−i2 | 0.020 / 0.146 | 0.182 / 0.275 |

Both exceptions occur on input 0. One donor's central measurements already violate a two-level positivity condition. Its displayed distance uses the algebraic continuation of c. The other donor has a valid disk and the target misses its edge by 0.012. Both exceptions admit a common physical witness inside the simultaneous repeat allowances, as verified below. All nine separate, unrefocused holdouts fall inside their central disks. Those radii span 0.193 to 0.297. A wide disk can include the target while giving a poor point prediction. This matters particularly for B's 0−i1 result.

| Forecast on held-out real and imaginary components | A → B, 10 | B → A, 10 | Unrefocused, 18 |
| --- | ---: | ---: | ---: |
| RMS of disk centre error, including the invalid donor | 0.0761 | 0.1413 | 0.1023 |
| RMS of ideal Fourier propagation from measured input | 0.0900 | 0.0557 | 0.1373 |
| RMS when all target coherences are set to zero | 0.1415 | 0.2024 | 0.1134 |

The conventional Fourier prediction propagates the independently measured initial matrix as UρU† with Uₘₙ = exp(2πimn/3)/√3. We followed the authors' convention of filling unmeasured *input* coherences with zero. This benchmark has the same targets, thermal calibration and scoring as the completion forecast. It uses different inputs. Their difference measures the benefit and cost of these particular assumptions. [Signed component forecasts and reproduction](study.py)

![Held-out distances and disk radii, with the minimum standardized errors for a common state](closure.png)

The shaded line and cap give the allowed radius. The dot gives the distance from the centre to the withheld measurement. The cross identifies the invalid donor.

## Can one state fit all the echoes?

For each preparation we asked how many repeat standard errors the worst-adjusted native echo would have to move before **one positive density matrix** could reproduce all 12 means from A and B. Define k as the maximum absolute echo residual divided by its own repeat standard error. We bounded its optimum from both sides. Each exact population or coherence sum imposes a lower bound, since the total possible movement in that sum is at most k times the sum of its standard errors. As an upper bound we supplied an explicit rational unit-trace matrix, verified every principal minor and substituted it into every native readout. The two bounds differ by less than 0.000002 in all five cases. This uses all outcomes as a consistency diagnostic after the held-out forecasts. [Five witness states](witnesses.csv) · [Exact check of both bounds](witness.py)

| Input | Smallest k, to three decimals | Within simultaneous repeat bands |
| --- | ---: | --- |
| 0 | 6.905 | Yes |
| 1 | 7.859 | Yes |
| 2 | 3.341 | Yes |
| 0−i1 | 5.063 | Yes |
| 1−i2 | 13.235 | No |

The deciding measurement on 1−i2 is **p₀−p₂**. A measures it directly on its native 1–2 transition, and B on its native 0–1 transition. A gives 0.0469 and B gives 0.2381. Their signed difference is −0.1912 with a simultaneous repeat allowance of 0.1424. A common normalized state and the published echo calibration cannot reproduce both. Under that calibration the discrepancy also bounds the mismatch of the two states. Detection with the effect (I + |0⟩⟨0| − |2⟩⟨2|)/2 would give half this difference. Its absolute lower bound after the repeat allowance is 0.0244. The actual *central* difference in p₀ alone is 0.1901 in magnitude. For the other inputs, compatibility with one fitted state leaves a range of genuinely different states possible. [Population and trace-distance bounds](uncertainty.py)

The earlier diamond study gave 0.03163 as an illustrative upper bound on every possible common future outcome contrast if the preparations matched to 0.01 in all nine component bounds. We also evaluated a narrower 95% family consisting of *all* directly duplicated native readouts in this experiment: the population difference and both quadratures of the shared coherence, for two routes and five inputs (30 means). Its upward t multiplier is 7.53, and the same population comparison on 1−i2 gives a trace-distance lower bound of **0.0412**. Under these calibration and repeat assumptions, that pair misses the earlier illustrative target. The all-84-channel lower bound of 0.0244 leaves that threshold unresolved. These two coverage statements use the same observations and different families. The balanced detection effect is inferred from the calibrated echoes.

## Could the detector gains account for the difference?

The final swaps give three population differences p₁−p₀, p₂−p₁ and p₀−p₂. Their sum is zero for every common state. The last difference is measured twice. With known echo polarities, any positive gain preserves each sign. On input 0 **all four measured means are negative**. Their signs cannot describe a single population ordering. Even a constant additive offset in each of the four readouts can be eliminated by subtracting the readings for two inputs. Between inputs 0 and 1 the four means increase by **0.1391, 0.1304, 0.1165 and 0.2224** in normalized units. For a common state on each input these would form the same impossible cycle, now among changes of populations. Each minimum on input 1 exceeds the corresponding maximum on input 0 across the five deposited echoes. This addresses fixed gains and offsets. Drift during the run, pulse imperfections and input-dependent effects remain possible.

The statistical strength depends on assumptions about the repeats. Under independent Gaussian replicates within each channel and input, the gain-only sign test gives a conservative family-adjusted one-sided p bound of 0.0431 across five inputs and both signs. The gain-and-offset test gives 0.0383 across ten input pairs and both signs, assuming independent acquisitions for different inputs. For each ordering all four signs must agree, so the largest of the four one-sided p bounds is used. Cross-channel independence is unnecessary. For differences of two five-echo means with unequal variances, the t(4) tail remains an upper bound: conditional on the independent sample variances, the unconditional tail is the expectation of the Gaussian tail evaluated at a square root of a weighted sum of two normalized χ²₄ variates. Convexity of v ↦ Φ(−t√v) for t ≥ 0 bounds this by the single-variance t(4) tail. Using all 30 sign choices as one exploratory family gives 0.0574 for the smallest bound. With only five repeats, a one-sided distribution-free rank comparison assuming exchangeability under equal distributions can attain at best 1/252 per channel, or 0.0794 after the 20 pair/sign choices. The ordering itself is exact for the stored echoes. [Sign and offset calculation](cycle.py)

## Calibration, uncertainty and scope

The archive provides five integrated echoes per output channel except one unrefocused quadrature with four. It contains 419 output values in 84 channels. Echo means share two single-valued thermal references and the initialized-state normalization. We used the deposited notebook's thermal population-difference ratio of 1.083 and recalculated its normalization directly from the initialized-state echoes. Neither shot counts nor independent calibration errors are supplied for these references. Acquisition times and cross-channel pairing are unavailable. We treated the published calibration as fixed and did not impose pairing.

Our simultaneous 95% repeat bands use two-sided Student intervals and a Bonferroni allowance over all 84 native output means. The upward-rounded multipliers are 9.86 for five replicates and 15.40 for four. They assume stable Gaussian noise and independent repetitions within each channel. They cover arbitrary dependence between different channels. A state inside the bands establishes compatibility at this precision. It does not certify that two realized states were equal. Pointwise disk membership uses exact rational comparisons. When the measured centre fails, the uncertainty check allows any positive state within the perturbation permitted by the repeat errors using the Frobenius norm. An unresolved disk test alone supplies no joint-state witness. The minimax calculation tests all native echoes together.

A diagonal phase shift applied *after* preparation leaves all energy-level populations unchanged. Averaging over such shifts also preserves them. Repairing the observed population cycle requires an effect capable of changing populations during the rotations, a difference in the applied readout, or a revision of the calibration assumptions. The authors separately measured thermal echoes on both transitions and studied static variation of the hyperfine coupling. Those two traces can constrain a distribution of local resonance frequencies before propagating the two pulse sequences. That would test a specific present physical variable against the signed route discrepancy. [Supplementary Notes 2 and 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-72390-z/MediaObjects/41467_2026_72390_MOESM1_ESM.pdf)

We subsequently propagated both routes at the local resonance frequencies inferred from these echoes. The ideal carrier reading depends only on the distribution of one transition conditional on the other being on resonance. Independent shifts can reproduce the observed difference under one timing choice. With timing and correlation selected from the plain sequence, both carrier forecasts miss its sign at the fitted line centres. [Thermal calibration, independent controls and reserved population forecasts](broadening/README.md)

Allowing the full pairing of local resonance frequencies shows how much the separate controls constrain A and B together. With identical marginal lines, correlation and cross echo, different pairings can still predict opposite signs. Combining the three basis preparations in calibrated proportions gives an independently testable zero signal on all eight plain analyzers. [Exact invariant and frequency-pairing study](pairing/README.md)

## Reproduction and data credit

The unchanged [tomography archive](Tomography_experimental_data.zip) was published by Marcos Rubín Osanz and colleagues on Zenodo under CC BY 4.0. It includes the original echo replicates and authors' reconstruction notebook. The loader verifies its SHA-256. The extraction, separate-route forecasts, simultaneous bands and minimax verification in this study are new analyses. [Source dataset and contributors](https://doi.org/10.5281/zenodo.18741561) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Run from the project root using the standard library. The population fixture exits 1 on the documented gap.

```sh
python3 -m foundations.local_dynamics.motion_phase.molecular_qutrit.study --out build/spin-routes/results
python3 -m foundations.local_dynamics.motion_phase.molecular_qutrit.witness
python3 -m foundations.local_dynamics.motion_phase.molecular_qutrit.cycle
python3 -m unittest simulator.test_molecular_qutrit
python3 -m simulator check --case molecular-qutrit-A --table
python3 -m simulator check --case molecular-qutrit-B --table
python3 -m simulator check --case molecular-qutrit-plain --table
python3 -m simulator check --case molecular-qutrit-populations --table
```

SciPy can find new witness matrices and Matplotlib can regenerate the figure. The lower and upper certificates are verified offline without either dependency.

```sh
python3 -m foundations.local_dynamics.motion_phase.molecular_qutrit.witness --generate build/spin-routes/witnesses.csv
python3 -m foundations.local_dynamics.motion_phase.molecular_qutrit.figure
```
