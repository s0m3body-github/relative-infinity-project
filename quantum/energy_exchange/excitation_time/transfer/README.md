# How an early reflected pulse can come from forward physical change

**Hajduch research note · 18 December 2026** · [One-page overview](Hajduch-early-pulse.pdf)

[Original rubidium study](../README.md) · [Data sources and digitisation](data/README.md) · [Runs and reproduction](#runs-and-reproduction)

**Follow-up** · [All 41 measured pulse envelopes, matched detector comparisons and live studies](scans/README.md). Historical JSON keys `mV` and `black_peak_mV` in the pulse and audit receipts denote **nV** on the source axes. The corrected code preserves the values, ratios and timing predictions.

A pulse starts interacting with a region before its maximum reaches the region. The outgoing field combines a prompt reflection with radiation from what the region has already stored. If those contributions cancel more of the trailing part, the largest reflected signal moves earlier. Every update can use only the present input and past state. A detector can then report an advance relative to a reference pulse. This explains how the sign can arise without reversing a physical change.

**The strongest test here is quantitative.** Across 26 control powers in one device, the forward linear model gives the observed direction of every plotted pulse shift. Its root mean square (RMS) error is 83.28 ns. In a separate device the precise +18 ± 1 ns reading remains unexplained by this implementation. The sign pattern supports the feasibility of the explanation. The errors prevent a claim of quantitative agreement across the experiments.

## One physical state and several readings

Use the measured pulse width and centre of the paired far-detuned reference. Start the region empty. At each step of the laboratory clock the real incident amplitude x drives two stored amplitudes a and b. On resonance with a fixed control tone the equations are

```
da/dt = −h a − Ω b/2 + √g x       db/dt = Ω a/2 − k b
y     = x − √g a                  E     = a² + b²
```

Here g is the radiative rate Γ₁₀, h and k are coherence decay rates γ₁₀ and γ₂₀, and Ω is the control Rabi frequency. Use Ω = 0 for the single-memory case. The equations use the weak-probe response and measured rates from [Cheng et al.](https://doi.org/10.1103/fkzb-fxv4), including the power conversion in the [supplement](https://arxiv.org/pdf/2409.07731v1). The reference clock and coherent exchange law are supplied. Accuracy is tested by changing the step and independently evaluating the conventional transfer function in frequency space. Both calculations assume the same linear physics.

The **physical record** contains incident samples, stored amplitudes and the outgoing field y. The **observer** can extract a maximum of |y|, a centre from a Gaussian fit, the energy centroid of |y|², or a phase slope from a frequency scan. These are different measurements even with the same apparatus. The order of updates never depends on which one is read. An early maximum cannot send a new disturbance ahead of its input. The impulse regression checks that all samples preceding a finite onset remain zero.

### Where the rest of the signal goes

For a midpoint step of length Δt let A and B be the averages of the two endpoint amplitudes. Direct multiplication of the two updates gives

```
E[n+1] − E[n] = Δt ( x[n]² − y[n]² − L[n] )
y[n] = x[n] − √g A                  L[n] = (2h − g) A² + 2k B²
```

For 2h ≥ g and k ≥ 0 this is a passive balance. Multiply by sample time and sum, starting and ending with negligible storage. The delay of the combined output y² + L relative to x² equals the integrated stored norm divided by the incident energy, which is nonnegative. The common sample duration cancels. This identity applies to **centroids**. It imposes no positivity condition on the time of a selected peak.

For example, the model at 7.6057 GHz sends 17.02% of the incident norm into reflection with a centroid of −18.98 ns. Its remaining effective loss term has a centroid of +13.46 ns. Their weighted mean is **+7.94 ns**. This is a prediction conditional on the passive representation. L includes loss of coherence and may include dephasing. The experiment did not measure L or the microscopic times of all emissions. A driven device also has a control field outside this probe balance.

| Control | Published shift (ns) | Predicted peak (ns) | Measured minus peak (ns) | Reflected centroid (ns) | Combined model delay (ns) |
|---|---:|---:|---:|---:|---:|
| Device 1, 7.799 GHz | +18 ± 1 | +22.15 | −4.15 | +22.19 | +10.30 |
| Device 1, 7.6057 GHz | −14 ± 4 | −18.60 | +4.60 | −18.98 | +7.94 |
| Device 2, −152.1 dBm | +269 ± 1 | +264.41 | +4.59 | +266.67 | +245.27 |
| Device 2, −138.1 dBm | −72 ± 49 | −129.98 | +57.98 | −126.43 | +83.00 |

The [four reported values](../cheng-delay-candidates.csv) come from Figs. 2f and 3f. Both Device 2 cases overlap the 26-point scan. The printed ± values are retained as widths, without inferring their joint distribution. The forward and independent spectral peak predictions agree within 0.001 ns here. Timing residuals of several ns survive that check. See [paired waveforms](results/pulses.json) and [time and energy balances](results/budget.json).

### What calibration can explain

* Reading Fig. 3e at its plotted coordinates gives 26/26 pulse signs and 23/26 frequency-slope signs. One spectral point digitises to zero. The two RMS errors are 83.28 and 150.99 ns, respectively. The observed minus predicted peak residual reaches +411.42 ns near the reflection minimum. Several bars have little or no graphical resolution. These sign counts are descriptive and share calibration and neighbouring settings.
* Fitting a single +0.04841 dB power offset to the 26 reflection magnitudes alone reduces the RMS errors to 72.93 and 112.79 ns. Omitting each magnitude in turn moves the fitted offset from +0.0061 to +0.0750 dB. The corresponding pulse RMS errors on all 26 settings range from 67.74 to 81.92 ns. The times never enter the calibration. Across the unadjusted sweep the smallest combined delay is +8.15 ns. Even across the omission checks, the largest absolute mismatch in the moment identity is below 1.1 × 10⁻¹¹ ns. This bounds numerical closure for these runs only.
* The [rate scan](results/ensemble.json) uses 4,096 Sobol points per box spanning one or two printed parameter widths, requiring positive dissipation or its zero boundary and the reported loss intervals. In the wider box all 3,734 accepted 7.799 GHz predictions lie between +20.98 and +23.74 ns. None falls within two printed widths of +18 ns. A finite sample cannot exclude every rate in a continuum. For Device 2 a single rate set must predict both pulses. Zero of 3,544 admissible sets in the smaller box and 135 of 2,433 in the wider box match both within one printed width. These counts describe sensitivity. The covariance of the rates is unknown.
* The two Device 1 cooldowns have different frequencies. The earlier nearby circle markers would give +23.93 and −24.31 ns. Preserve them separately from the table and triangle markers. A 105 ns input gives two lobes and a dominant peak at +160.61 ns, compared with +159 ns in the supplement. At −115.1 dBm the predicted delay is +0.51 ns.
* Gaussian fits to the published black curves give +17.74, −15.16, +265.36 and −74.65 ns in table order. Fits to the coloured observations give +17.41, −14.80, +271.64 and −87.15 ns. These are [our graph-based extractions](results/audit.json), with different processing from the printed shifts. Keep all three records. The authors' plotted prediction for Device 1 is substantially closer to the first reading than our implementation.

## Detector sensitivity across the power scan

The [readout study](readout.py) keeps the measured powers, the magnitude-calibrated powers and the nominal 1 dB grid starting at −152.1 dBm distinct. It applies the same three readings to weak-drive and finite-drive waveforms. The latter uses a three-level density matrix with Γ₂₁ = 2Γ₁₀, γ₂₁ = h + k, and the reported weak-probe scale −162.3 dBm assumed for the pulsed scan. This is an alternative model with independent dephasing. The passive identity above was derived only for the linear version. The small-drive limit is checked against the conventional linear response. The reported pair of nominal powers gives +267.81 and −115.18 ns for the finite-drive peaks.

All 18 combinations in the [full results](results/readout.json) give the 26 observed directions. This means the signs alone cannot choose between the candidate rules. The table gives RMS errors against the same 26 pulse shifts. Entries are in ns.

| Powers | Linear peak | Finite-drive peak | Finite-drive energy centroid | Finite-drive Gaussian fit |
|---|---:|---:|---:|---:|
| Plotted coordinates | 83.28 | 68.77 | 81.07 | 86.18 |
| Reflection magnitude calibration | 72.93 | 60.16 | 74.53 | 76.62 |
| Nominal grid | 74.44 | 61.41 | 75.68 | 78.06 |

The smallest RMS error in this exploratory comparison is 60.16 ns. It has a median absolute error of 6.73 ns. The two settings with measured reflection magnitude below 0.1 give 213.02 ns RMS, compared with 11.78 ns for the other 24. Both settings remain in every primary score. Their digitised shifts are +386 ± 77 and −279 ± 271 ns. The corresponding peak predictions are +515 and −551 ns. The predicted envelopes both have a second lobe above the 1% prominence threshold. This suggests checking the actual pulse records and the peak extraction near extinction. It does not show that the experimental readout is wrong. The data motivated these alternatives, so the improvement needs an independent test.

## Two other experiments on the observation rule

### Both neutron exits before any ratio

[Masiello et al.](https://doi.org/10.1038/s41534-026-01376-y) report two detector rates and inferred path weights. On the [Figure 3 scan](https://arxiv.org/pdf/2606.24798) use alternate phases for calibration and predict the intervening phases, then reverse the split. Give the exits separate gains and one shared visibility and phase origin. A forward sum and difference of the two path amplitudes gives nonnegative port probabilities adding to one before detection. The conventional cosine formula gives the same rates.

| Held phases, both ports | RMS in plotted error widths, first split | Second split |
|---|---:|---:|
| Independent constant rates, no interference | 53.83 | 53.33 |
| Two paths, phase origin fixed | 2.35 | 2.55 |
| Two paths, phase origin calibrated | 1.70 | 1.79 |

This is a test of a 35-phase calibration scan, with residual discrepancies even after phase calibration. It does not reconstruct the full weak experiment from event records. In a separate unbalanced preparation the real path readings extend to −1.414 and +2.414. A path tag rotating forward in one arm gives a signed response after conditioning on an exit. That response can leave the interval [0, 1] even though both exit counts are positive.

The ideal weak formula fails badly near destructive interference. At −3.20587 rad the first balanced imaginary component is −1.68 ± 0.71 against −15.55 predicted. At +3.10669 rad it is +1.99 ± 9.12 against −28.65. Keep both and the alternative extraction. A synthetic counting check with 8,192 trials at each phase of the **different** Fig. 3 grid gives a positive background-corrected denominator only 49.4% of the time at its nearest balanced dark setting with nominal brightness and zero phase jitter. This illustrates how ratios can break down. It cannot correct either measured discrepancy. Do not treat the derived ratios as new independent counts. [Measured comparisons](results/neutron.json) · [Published curve audit](results/audit.json) · [Sensitivity](results/ensemble.json)

### Mirroring a molecule

For [Han et al.](https://doi.org/10.1038/s41586-025-09455-4) take the measured relative forward–backward phase delays for one handedness R and predict their negatives for S. This tests symmetry of a relative delay. A microscopic law of ionisation, including the infrared transition, remains to be derived. The [ETH data](https://doi.org/10.3929/ethz-b-000741781) contain measurement figures and theoretical curves. Use the labelled Fig. 3f series as printed.

| Sideband | Measured S (as) | Prediction from R (as) | S minus prediction (as) | Authors’ theory for S (as) |
|---|---:|---:|---:|---:|
| 8 | −53.14 ± 36.88 | −65.49 ± 24.79 | +12.35 | −40 |
| 10 | −23.38 ± 43.07 | −39.30 ± 31.81 | +15.92 | −24 |
| 12 | −7.60 ± 31.31 | −11.71 ± 38.71 | +4.11 | +4 |

All three residuals are within 0.30 combined widths if the two uncertainties are independent. Unknown correlations matter. The [full record](results/molecule.json) includes the attainable uncertainty limits. Phase fits to the Fig. 3d traces give magnitudes of 53.43, 23.37 and 7.67 as, closer to the S magnitudes than the R series. Retain the published assignments and flag the difference for verification. Both Fig. 4c traces have ambiguous labelling, so the transfer uses the separately labelled 4a and 4b records.

For each of two 19 × 49 angle–delay maps, fit the twice-infrared harmonic and set 90° as the phase origin. Compare 17 interior angles to accommodate the undefined theoretical endpoint phases. Preserve the full measured comparison separately. The mirror prediction gives 47.16 as RMS, copying the original angles gives 127.62 as, the zero-delay control gives 47.57 as, and the same phase extraction on the S theory map gives 60.06 as. The slight mirror advantage over zero changes under removal of contiguous samples. Eight [analysis choices](results/ensemble.json) vary period, linear background and a fourth harmonic, with eight deletions each. This cannot select a physical mechanism.

## Research decision

Keep coherent forward evolution and an explicitly specified observer as a viable account of the sign. This work assumes phase coherence, ordinary detection and independently calibrated material response. It neither derives a finite universal capacity nor establishes whether time is fundamental. The three experiments concern different physical quantities. They share a way of separating the evolving system from a reading, with different material laws and controls. They add no GR/SR parity points.

The next target is the **+18 ± 1 ns Device 1 discrepancy**. Identify the exact cooldown, obtain independently calibrated complex off-resonance data, and constrain background phase, detuning and instrumental delay before opening the timing comparison. Predict both measured envelopes with a fixed detector algorithm. Compare against the published curves and retain the current miss. The first cooldown at a different frequency cannot replace the second. For neutrons the missing independent check is simultaneous port counts, blocked-arm backgrounds and phase calibration at the actual weak settings. For molecules resolve the trace provenance and covariance before claiming a transfer advantage.

## Runs and reproduction

All runs used the private shared scheduler. Work from the project root with the pinned revisions available on Brain. Each JSON under `results/` contains the job ID, revision and scheduler evidence payloads. Parent hashes are included for reductions. The standalone extract includes sources and results. Scheduling requires the project runtime.

| Recipe or study | ID | Pinned revision |
|---|---|---|
| signed-archive | `2d53cb9764da4a6ebfb9cf889f3ecbf6` | `b52fe86862649446321721ccfccd6cf0461b4954` |
| signed-transfer, neutron | `49dae9024dcd41e19cc63398ca0ce11d` | `75865affada106c5faa481c163ef944816718c26` |
| signed-transfer, molecule | `a2edd6e13dc94c1db5b296b6193b139f` | `75865affada106c5faa481c163ef944816718c26` |
| signed-pulses | `d680746e5f1b4a2787e8c6556c805dac` | `0026f82a4e7afa5d4993232f45c16e42571ac02f` |
| signed-curve-audit | `14c026cbe1d34c1baf2f9751373467cc` | `0c24441c1d62dc3ec359adf91a34654398546f77` |
| signed-ensemble, 89 jobs | `194e62f6a48c4703bdf3256dc31f8c36` | `4b9a208bb395eb100fb79683f8dd16a37f849219` |
| signed-budget, 28 jobs | `c779f0ccd5a34b9fbb95687027a7ee56` | `2a983bd3b694aed22ec858f5542bf227bcd30e3e` |
| signed-readout, 27 jobs | `8dec3e0cc01841dfacf67f2df969e56c` | `d0ba88d53887eeb932c63b9138953404a030019b` |

The reductions are `6104a9b1769d4221b4161a03eb4a3510`, `285be35e16e849c99c48d57cba628036` and `91bd6e94a6f6415aa51d5867bb8dfcf6`, in that order. Use the scheduler to fetch or repeat them. For the other two studies substitute the matching name, ID and revision.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 8dec3e0cc01841dfacf67f2df969e56c --json
python3 -S -m rip_queue.client fetch 91bd6e94a6f6415aa51d5867bb8dfcf6
python3 -S -m rip_queue.client start signed-readout --revision d0ba88d53887eeb932c63b9138953404a030019b
python3 -S -m rip_queue.client submit signed-transfer --param sample=neutron --revision 75865affada106c5faa481c163ef944816718c26
python3 -S -m rip_queue.client submit signed-transfer --param sample=molecule --revision 75865affada106c5faa481c163ef944816718c26
```

The curve audit runs eight regression tests. The early audit rejected tiny PDF segment reversals at rounded joins. It now guards reversals above 0.015 pt and sorts smaller ones. Early storage trials failed because the sampling duration was applied only to integrated storage. The corrected calculation cancels it against the same factor in the incident energy and passes both storage tests. Only the corrected runs are tabulated. The measurements and waveform calculations are unaffected.
