# Which molecules contribute to the two population readings?

Two pulse sequences apply the same three-level Fourier operation to a crystal of ytterbium molecules. Route A reads the difference in populations of logical levels 0 and 2 through the 1–2 resonance. Route B reads it through the 0–1 resonance. For the input (|1⟩ − i|2⟩)/√2, the archive gives **A = 0.0469, B = 0.2381 and A − B = −0.1912**. The simultaneous repeat allowance for the difference is 0.1424. Could the two detectors be sampling molecules with different local resonances? [Original experiment](https://www.nature.com/articles/s41467-026-72390-z) · [Earlier extraction and uncertainty](../README.md)

There is an exact simplification for a frequency-selective detector. Once its resonance is specified, only the distribution of the *other* transition frequency among those molecules enters the calculation. One shared local frequency shift then predicts exact agreement when the two carriers select the same resonant molecules. The real carriers can select different molecules. With a separate scan setting their offsets, a shared hyperfine shift gives a small positive difference at the nominal timing. Independent shifts can give the observed sign and size. Choosing the correlation and timing using the unrefocused controls gives a different result. Allowing three different readouts in the refined fits, the controls select forecasts of +0.0533 with measured input and +0.0437 with local preparation pulses. Both miss the sign. The five refocused differences were already known from the earlier study and were excluded from every calibration and model-selection score here.

## What the thermal echoes determine

Each transition has 512 archived time samples in Fig. S2. We fitted each echo's magnitude on the even-indexed samples within 2.4 µs of the archived centre, then scored the odd samples in the same interval. Echo time origin and gain were free for each transition. The late samples beyond 4 µs set a root-mean-square magnitude floor. These are interleaved portions of the same acquisition. The errors below describe waveform discrepancies and carry no independent-shot probability interpretation. [Thermal traces](FigureS2.zip) · [Calibration code](thermal.py) · [Supplementary Notes 2 and 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-72390-z/MediaObjects/41467_2026_72390_MOESM1_ESM.pdf)

| Local spread model | Width 0–1, MHz | Width 1–2, MHz | Held-out RMS 0–1 | Held-out RMS 1–2 |
| --- | ---: | ---: | ---: | ---: |
| Separate Gaussian widths, finite detection pulses | 0.5430 | 0.3743 | 0.0270 | 0.0286 |
| One fractional hyperfine spread, fitted | 0.4680 | 0.4074 | 0.0318 | 0.0317 |
| Published fractional spread of 0.0015 | 0.4243 | 0.3693 | 0.0402 | 0.0286 |
| One static field spread, fitted | 0.4519 | 1.1863 | 0.0344 | 0.1029 |
| Separate Gaussian widths, instantaneous detection pulses | 0.3424 | 0.2886 | 0.0266 | 0.0267 |
| Separate Lorentzian half-widths, finite detection pulses | 0.6600 | 0.4154 | 0.0262 | 0.0213 |

Gaussian entries are standard deviations. The widths depend on the assumed line shape and tipping pulses. The published 12-state spin Hamiltonian at 0.2 T gives transition derivatives of 282.86 and 246.22 MHz per unit fractional change of both hyperfine couplings. Its field derivatives are 63.97 and 167.93 MHz/T. These slopes account for the particularly poor 1–2 echo under the field-only hypothesis. The fitted common fractional hyperfine spread is 0.001655. The Hamiltonian's nominal frequencies are 335.97 and 360.40 MHz. We use its derivatives and anchor the resonances to spectroscopy near the apparatus carriers of 333 and 359.9 MHz. Gaussian peak-plus-background fits in the separate Fig. S1a scan give offsets of −0.1215 and −0.0662 MHz. We repeat the carrier analysis using zero offsets and using the highest tabulated samples, which give 0 and +0.10 MHz. Receiver response and asymmetry limit this centre calibration. [Independent frequency scan](FigureS1.zip) · [Fitted widths and centres](calibration.json) · [Authors’ discussion of pulse bandwidth](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-72390-z/MediaObjects/41467_2026_72390_MOESM2_ESM.pdf)

For the Hahn echo, let d be the local detuning in MHz, Ω = 1/(2 × 0.750 µs), ν = √(Ω² + d²), a = Ω/ν, b = d/ν and h = πν/(2Ω). The square half pulse generates transverse magnetization and the full pulse selects its refocused component. With the chosen receiver phase the pathway weight is

    K(d) = (a sin h)² a [sin h − i b (1 − cos h)].
    E(t) ∝ ∫ p(d) K(d) exp[2πi d(t − t₀)] dd.

This keeps the spectrometer's limited tipping bandwidth inside the width estimate. We add the late magnitude floor in quadrature as a descriptive receiver model. The two thermal signals depend on their respective marginal distributions. For fixed marginals, positive, negative and zero correlations give identical predictions for these signals.

## A frequency-selective measurement reduces to one variable

Write D(d₀₁,d₁₂) for the signed population after preparation, evolution and any analyzer pulses. Under the static-disorder model the time-domain signal is the thermal echo with D inserted in the integral. The Fourier amplitude at zero offset in a two-sided, ideally resolved spectrum is proportional to the active-transition density at zero times K(0) times the conditional mean of D. Dividing by the corresponding thermal reference cancels the density and K(0). This assumes a nonzero reference, common receiver response, uniform thermal normalization over each narrow line, and a continuous conditional signal at the carrier. If the readout selects transition a, its normalized result is therefore

    measured population difference = E[D | dₐ = 0].

For Gaussian detunings with means μ, standard deviations σ and correlation r, the remaining transition b has conditional mean μᵦ − r σᵦ μₐ/σₐ and variance σᵦ²(1 − r²). At centred carriers, reversing the sign of r leaves every such ideal carrier reading unchanged. For |r| = 1 both routes select a molecule resonant on both transitions. Each pulse then has its prescribed angle. The final population permutations reconcile the two readings for every input and every tested spacing. This conclusion extends to a single local variable with a unique common resonant value and identical preparation at that value. It is an exact statement under the stated dynamics. The rest of the crystal can have arbitrary static frequency spread. [Conditional calculation](line.py) · [Published pulse table transcribed from Fig. 3c](sequence.py)

A real acquisition multiplies the signal by a time window. We calculate the signed reading as the real part of the windowed signal divided by the complex thermal reference. The resulting frequency weights can have either sign. We tested the full rectangular window on the 512 archived sample times, approximately −2.5 to +17.95 µs about the thermal echo, and a central rectangle within ±1.25 µs. An echo-peak readout and an unweighted crystal average are additional sensitivity checks. The experiment describes a Fourier transform and phase correction. The precise gate, weighting and phase convention for the deposited integrated tomographic readings are unresolved. [Detection model](forecast.py) · [Methods](https://www.nature.com/articles/s41467-026-72390-z)

## From a prepared molecule to the reserved readings

In the two-carrier rotating frame the diagonal energies divided by h are (0, d₀₁, d₀₁ + d₁₂). We propagate each square manipulation pulse with its driven two-level block and its spectator phase. A manipulation π pulse lasts 0.360 µs. Route A and B use the 18 pulses before their different final swaps, where the experimental readout occurs. Adding each route's nineteenth pulse gives the same Fourier matrix as the nine-pulse plain sequence, up to a global phase, on resonance. All eight on-resonance tomography analyzers give the intended signed observables. The clock choices were constant pulse-centre spacings of 0.36, 0.54, 0.72 and 1.08 µs, plus consecutive pulses with zero edge-to-edge delay. The latter is a different schedule for unequal angles. The static model neglects drive-amplitude variation, relaxation, unwanted transitions, and changes of detuning during a shot. [Exact pulse-block update](pulses.py) · [Independent matrix-exponential checks](test_model.py)

We compared two inputs. The first assigns each molecule the same measured effective state, using the authors’ zero convention for unmeasured input coherences. The second starts each molecule in the effective |0⟩ state and applies the preparation pulses at its individual detunings. The second assumes homogeneous pseudo-pure initialization. Checking its nominal schedule on 14 deposited initial-state channels gives RMS 0.0782 with shared hyperfine variation and 0.0560 with independent shifts. On the 1−i2 input, both recipes for these local pulses predict zero for 2 Re ρ₁₂ while the archive gives +0.0936. [Preparation check](preparation.py) · [Calibrated echo replicates](../records.py)

| Prediction for the 1−i2 input | A | B | A − B |
| --- | ---: | ---: | ---: |
| Measured | 0.0469 | 0.2381 | **−0.1912** |
| Shared hyperfine, 0.36 µs, measured input | 0.3260 | 0.3200 | +0.0061 |
| Shared hyperfine, 0.36 µs, local preparation pulses | 0.3337 | 0.2787 | +0.0551 |
| Independent shifts, 0.36 µs, measured input | 0.0969 | 0.2488 | −0.1519 |
| Independent shifts, 0.36 µs, local preparation pulses | −0.0305 | 0.2532 | −0.2836 |
| Correlation and spacing chosen from plain controls, measured input | 0.3093 | 0.2560 | **+0.0533** |
| Correlation and spacing chosen from plain controls, local pulses | 0.2981 | 0.1946 | **+0.1035** |

This table uses the fitted scan centres and ideal carrier resolution. With the full rectangular window at 0.36 µs, the four fixed model/preparation rows give −0.0134, +0.0306, −0.1530 and −0.2862 in the same order. Across all five inputs at the nominal carrier setting, the independent-shift measured-input model meets all ten individual repeat bands and all five difference bands. The shared-hyperfine calculation misses four individual readings and one difference. Five-difference RMS errors are 0.0800 for independent shifts, 0.1179 for shared hyperfine variation, and 0.1040 for identical ideal Fourier outputs. The bands cover repeat noise conditional on the archived gains. They exclude uncertainty in input tomography, timing, frequency centres and receiver calibration. The molecular propagator uses ordinary quantum dynamics throughout.

Holding both fitted marginal widths fixed isolates the effect of frequency correlation. For measured input at 0.36 µs the carrier forecasts for r = +1, +0.5, 0, −0.5 and −1 are +0.0046, −0.1023, −0.1519, −0.1464 and +0.2082, respectively. All five candidates give precisely the same two thermal waveforms. The differences among forecasts enter through pulse evolution and selection on different resonances. [Readout and centre sensitivity calculation](checks.py)

![Thermal echo traces and predictions for all five reserved route differences](thermal_routes.png)

The third panel uses measured input. The first two forecasts there use 0.36 µs spacing. The crosses use correlation and spacing inferred from the plain controls. All plotted error bars use the earlier simultaneous family of 84 native output means. [Figure calculation](figure.py)

## What the separate controls can choose

The control score gives equal weight to eight signed native readouts on each of three basis inputs after the *plain* Fourier sequence. It includes the three-pulse analyzers for both quadratures of the 0–2 coherence. These are separate measurements on the same apparatus with shared calibration. We minimized the 24-reading RMS using these controls alone. We retained each earlier scan because the answer depends on which alternatives compete. [Control measurements and propagation](controls.py) · [Original and refined scans](study.py)

| Correlations offered to the control fit | Selection with measured input | Forecast A − B | Selection with local pulses | Forecast A − B |
| --- | --- | ---: | --- | ---: |
| Original four families, three readouts, five timings | Independent, 0.36 µs | −0.1519 | Independent, 0.36 µs | −0.2836 |
| Free-width correlation in steps of 0.25, also retaining shared hyperfine | +0.75, zero edge delay | −0.0278 | +0.75, zero edge delay | −0.0942 |
| Continuously refined correlation on carrier, five timings | +0.9831, 1.08 µs | +0.0533 | +0.9773, 1.08 µs | +0.1035 |

The refined carrier control RMS values are 0.0732 and 0.0892. Both fits choose the longest offered centre spacing. These numbers characterize the assumed schedules. They provide no independent pulse-clock calibration. Dropping each basis input from the control fit in turn gives forecasts from +0.0474 to +0.0537 for measured input, and −0.0629 to +0.1024 for local pulses. Repeating the full carrier profile with exactly centred lines gives +0.0304 and −0.0722. Using the scan's tabulated maxima gives +0.0311 and −0.0752. The sign of the local-pulse prediction is particularly sensitive to the centre calibration. [Control-only carrier profile](profile.py) · [Frozen choices for both inputs](control_selection.json)

We also refined the correlation continuously for **each finite window** at all five schedules. The table gives the lowest control RMS found for each readout using the Fig. S1a fitted centres. The searches included both endpoints, the intervals adjoining them, and all sampled local minima on a 25-point correlation grid. The last two columns contain predictions on the same reserved 1−i2 input.

| Assumed readout | Control RMS, measured input | Control RMS, local pulses | A − B, measured input | A − B, local pulses |
| --- | ---: | ---: | ---: | ---: |
| Ideal carrier | **0.0732** | 0.0892 | **+0.0533** | +0.1035 |
| Full recorded rectangle | 0.0782 | **0.0881** | +0.0153 | **+0.0437** |
| Central rectangle, ±1.25 µs | 0.1241 | 0.1326 | −0.1213 | −0.1964 |

For the full rectangle both preparations select 0.54 µs pulse centres, with respective correlations +0.9679 and +0.9638. The local-pulse fit predicts A = 0.2719 and B = 0.2282. Most of its discrepancy comes from A, measured at 0.0469. The central rectangle with local pulses recovers the signed difference to 0.0052, but its RMS on the independent controls rises from 0.0881 to 0.1326. That short-window fit also misses a different reserved input, |1⟩. The short window with measured input meets all five difference bands at its control optimum and has a larger control RMS of 0.1241. The readout was selected solely on the 24 controls. The small separation between the full-window and carrier RMS values is insufficient to identify the apparatus window. [Finite-window fits](windows.py) · [All five contrasts, residuals and numerical refinement at each selected window](window_forecasts.csv)

For the measured input and 0.36, 0.54, 0.72 and 1.08 µs centre spacing, the control fit selects r = 0.854, 0.935, 0.963 and 0.983 respectively. The combination τ√(1 − r²) runs only from 0.187 to 0.198 µs. Multiplying it by 2πσᵦ gives the conditional RMS phase spread of the other transition over one nominal interval. The controls constrain this phase combination more consistently than they determine either timing or correlation separately. Finite driven rotations also depend on detuning during the pulse, so the tradeoff is approximate.

The original 60 configurations per input model are retained. For the decisive contrast, shared hyperfine variation spans [−0.0813,+0.0878] with measured input and [−0.1194,+0.1757] with local pulses. Independent shifts span [−0.1745,+0.0120] and [−0.3251,+0.1549]. Giving the same free marginal widths perfect positive correlation spans [−0.1263,+0.0477] and [−0.1964,+0.0730]. The scan also includes perfect anticorrelation. These are extrema over the specified grid of physical assumptions, without probability weights. [All 120 original configurations with control and target errors](original_scan.csv)

## Which measurement could close the loop?

Figure 2c already probes both transitions in one sequence. A half pulse at the 0–1 carrier changes the population seen in the 1–2 echo. Its excitation probability varies only from 0.500 on resonance to 0.484 at a 0.543 MHz offset and 0.438 at twice that offset. After fitting time origin and receiver scale on even samples, the held-out magnitude RMS on 63 odd samples through 5 µs is 0.04317 with shared hyperfine variation and 0.04352 with independent shifts. Allowing a complex gain and checking both receiver quadrature signs gives 0.0841 or 0.0646 for shared variation and 0.0877 or 0.0651 for independent shifts. This single-pump record has little power to separate them at the observed residual level. [Archived complex traces](Figure2_panelc.zip) · [Calculation](cross_echo.py)

A narrow excitation at several known offsets on 0–1, with a frequency-resolved reading on 1–2, would directly measure the conditional line. Under the Gaussian model its centre moves by r σ₁₂/σ₀₁ times the excitation offset. The independent-shift model predicts zero slope. The common hyperfine model predicts +0.871 MHz/MHz. The measured-input carrier control fit gives +0.678 MHz/MHz. Finite excitation and receiver bandwidths must be calibrated to interpret those slopes. The alternative route with the least new data is to recover the actual sequence timing and readout window from the instrument records, fix them, and replay the existing targets. Neither route requires a history variable. Establishing these apparatus inputs would make a failed prediction substantially more informative about the proposed local state.

A subsequent study varied the full joint distribution at fixed marginal lines and tested the whole archived cross echo. Two explicit distributions with identical correlation and control readings give opposite route differences. A separate exact mixture of measured basis preparations predicts eight zero readings within their repeat allowances. [Frequency pairing, joint regions and proposed measurement](../pairing/README.md)

## Reproduction and data credit

Rubín-Osanz and colleagues deposited the three original ZIP files under CC BY 4.0. The archive loaders verify their SHA-256 digests. Initial and output tomographic replicates are shared with the parent study. The conditional reduction, pulse reconstruction, calibration splits, cross-echo comparison and forecasts here are new analyses. [Source archive](https://doi.org/10.5281/zenodo.18741561) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Pulse-table source](https://arxiv.org/abs/2512.15611)

From the project root, the four simulator cases and an independent scalar implementation run with the Python standard library. The ideal Fourier reference predicts A − B = 0 in all four cases. Exit status 1 reports an experimental gap.

```sh
python3 -S -m unittest simulator.test_thermal_routes
python3 -S -m simulator check --case molecular-thermal-shared --table
python3 -S -m simulator check --case molecular-thermal-free --table
python3 -S -m simulator check --case molecular-thermal-profile-measured --table
python3 -S -m simulator check --case molecular-thermal-profile-pulses --table
```

With NumPy, SciPy and Matplotlib installed, these commands rebuild both calibrations, the sensitivity grid, control fits and waveform checks. The quadrature for the thermal waveforms uses 2,401 frequencies across ±6 MHz. For the population integrations, the Gaussian standardized variables span ±7 at 481 × 181 resolution. Repeating the longest full-window schedule at correlations −1, 0, 0.5 and 1 on a 601 × 241 grid changes the tested controls and route readings by less than 1.4 × 10⁻¹³. This is a numerical refinement check for the specified configurations.

```sh
study=foundations.local_dynamics.motion_phase.molecular_qutrit.broadening
out=build/thermal-routes/results
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1
python3 -m "$study.thermal" --out "$out/calibration.json"
python3 -m "$study.study" --out "$out"
python3 -m "$study.study" --refine-correlation --out build/thermal-routes/refined
python3 -m "$study.checks" --out "$out"
python3 -m "$study.profile" --out "$out"
python3 -m "$study.windows" --out "$out"
python3 -m "$study.cross_echo"
python3 -m "$study.preparation"
python3 -m unittest "$study.test_model"
python3 -m "$study.figure" --out build/thermal-routes/thermal_routes.png
```
