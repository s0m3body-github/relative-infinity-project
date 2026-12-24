# What do two molecular resonance lines determine together?

For the input (|1⟩ − i|2⟩)/√2, two routes through the same three-level ytterbium molecule give different values of p₀ − p₂. Route A gives 0.0469 and route B gives 0.2381. A previous model chose a correlation between the two molecular frequencies from independent controls and missed the sign of A − B. Here we let the frequencies be paired differently within the crystal while preserving both measured thermal line profiles. We ask how much of the result those controls determine. [Original experiment](https://www.nature.com/articles/s41467-026-72390-z) · [Raw measurements](https://zenodo.org/records/18741561) · [Thermal calibration and Gaussian-correlation forecasts](../broadening/README.md)

**One prediction closes exactly under the common measured-input assumption.** A particular mixture of three measured preparations has equal populations in every level and no coherence. All eight kinds of echo must vanish for that mixture under common unitary evolution. The archived readings meet their simultaneous repeat allowances.

**The individual route A reading remains underdetermined.** We constructed two positive frequency distributions with identical marginal lines, zero Pearson correlation, the same full predicted cross-transition echo, and the same 24 unrefocused controls and nine other refocused readings. One distribution gives A = 0.1402 and the other gives A = 0.3359 at the same B = 0.2381. Only 0.1402 lies inside the measured A band, 0.0469 ± 0.0985. The two distributions are examples allowed by specified calibration measurements. The experiment has yet to determine the pairing in the crystal. [Two explicit distributions](paired_ensembles.json) · [All 34 signed readings and residuals](replay.csv)

![Two frequency pairings and their joint population forecasts](pairings.png)

The heat maps give probability density relative to independent frequencies. Equal horizontal and vertical sums preserve both thermal spectra. The shaded region is the convex hull of jointly attainable A and B points selected using just the 24 controls, with local preparation pulses and a 0.54 µs interval. The diamonds also obey the nine extra readout constraints used in the diagnostic below. The rectangle gives the individual simultaneous repeat bands.

## Can the archived Fourier readings identify the receiver window?

The paper identifies Fig. 2c as the traces used for the initial 0−i1 tomography. Supplementary Note 4 identifies that tomography with the fifth input measurement. The deposition has four corresponding scalar files and four 512-sample complex traces spaced by 40 ns. It has no instrument run IDs or pulse program linking the exports. The tomography notebook starts with the scalars. The Methods identify a phase-corrected Fourier amplitude at resonance. The exact window, baseline and per-channel phase settings are unspecified in the material we recovered. [Paper and supplementary material](https://www.nature.com/articles/s41467-026-72390-z) · [Trace archive](../broadening/Figure2_panelc.zip) · [Scalar archive and authors’ notebook](../Tomography_experimental_data.zip)

Three channels share the 333 MHz receiver. For each fixed window, we calibrated its two real gain and phase parameters on the real- and imaginary-coherence scalars (338.72 and 37,259.71), then predicted the remaining population scalar, **703.28**. This uses the signed real projection of the complex sum at the carrier. We also cycled which channel was withheld.

| Receiver assumption | Predicted population scalar |
| --- | ---: |
| Full 512-sample record | +571.64 |
| Full record after subtracting the complex mean after 6 µs | +2,283.02 |
| Central rectangle within 1.25 µs of 2.5 µs | −7,371.94 |
| Central rectangle after the same late baseline subtraction | −4,246.72 |

The raw full record comes closest in this split. Its two-channel calibration matrix has condition number 84, and holding out the large coherence gives 48,439 against 37,260. A common magnitude gain on the full record also fails to reproduce the three scalars exactly. The 359.9 MHz transition has only one scalar and its own receiver gain. Searching 27,466 rectangular windows containing the strong echo peak and at least 32 samples finds multiple near-matches after fitting gain and phase. Such a search uses the third scalar for selection. It cannot validate the selected window on that scalar. No independent uncertainty or exact extraction recipe accompanies these four scalars. We therefore carried both finite windows and both baseline choices through the population study. [Leave-one-channel-out results](receiver_holdout.csv) · [Raw Fourier calculation](receiver.py)

## An exact test that needs no frequency pairing

Using the deposited input calibrations as fixed, give the three effectively diagonal basis preparations probabilities **0.329221, 0.322464 and 0.348315**. The unrounded rational weights give exactly I/3 when the same input density matrix is assigned to every molecule for each preparation. Every unitary preserves I/3. Each native population difference or coherence analyzer is traceless. Its weighted output is therefore zero for every molecular detuning separately, and stays zero under any common linear receiver weighting. This also applies to a common unital evolution, meaning one that preserves I/3. Detuning-dependent preparation can violate the premise.

The largest measured discrepancy occurs on the 1–2 population reading, −0.04362 with simultaneous allowance 0.07414. All eight comparisons pass. Conversely, every model satisfying this identity requires a worst-channel residual of at least **0.58833** times its repeat allowance on the 24 controls. At 0.54 µs the full-window calculation with measured input attains that floor. This separates the measured failure to reproduce every central value from a failure at experimental precision. [Exact rational calculation](mixture.py) · [Paired simulator measurement](../../../../../simulator/README.md)

## Which refocused readings do the 24 controls permit?

We reused the measured line centres and the two free Gaussian widths from the thermal calibration. Each marginal is truncated at seven standard deviations and divided into n equal-probability bins. Within each rectangle the two frequencies are independently distributed according to their respective restricted Gaussian lines. Its **mass** Pᵢⱼ is free. Every row and column sums to 1/n. One such table describes the whole crystal for all input preparations, control pulses, readouts and both routes within a given model.

For each cell we integrate the rotating-frame pulse dynamics over both frequencies. The normalized reading has the form ΣPᵢⱼ Kᵢⱼ. The thermal reference in the denominator is fixed by the detected transition's marginal, so this is linear in P even for signed finite-window Fourier weights. Late-baseline subtraction removes the mean after 6 µs from both the thermal reference and the driven waveform before taking their ratio. The ideal carrier selects its active-frequency bin and evaluates the pulse response at exactly zero detuning. We reused all five schedules and both preparation prescriptions from the preceding study. The grid sizes 8, 16, 32 and 64 control how finely the *pairing* can vary. Numerical integration within each bin is a separate calculation. [Integrated pulse and receiver response](response.py)

For each configuration we first minimized the largest residual divided by its inherited repeat allowance on the eight native channels of three unrefocused inputs. At factor ≤1, the feasible distributions define a single joint region for all ten future A and B readings. We optimized linear combinations over this region and saved the resulting A and B together. We then asked a different question using the ten previously reserved measurements: can one distribution reach all ten repeat bands simultaneously while satisfying the 24 controls? The targets have no role in the first calculation. Likelihoods for individual distributions would require additional statistical assumptions. [Linear programs and primal/dual checks](bounds.py) · [Control feasibility, joint target test and signed contrast ranges](control_bounds.csv) · [Joint projections](regions.csv)

| Input | Measured A − B | Allowed A − B, common measured input | Allowed A − B, local pulse preparation |
| --- | ---: | ---: | ---: |
| 0 | −0.015 | [−0.706, +0.466] | [−0.842, +0.492] |
| 1 | −0.121 | [−0.819, +0.574] | [−0.889, +0.674] |
| 2 | +0.034 | [−0.262, +0.615] | [−0.446, +0.825] |
| 0−i1 | +0.038 | [−0.458, +0.599] | [−0.671, +0.633] |
| 1−i2 | −0.191 | [−0.448, +0.687] | [−0.854, +0.964] |

These are 64-bin, full-window, raw-baseline projections at 0.54 µs centre spacing. Endpoints in different rows can be attained by different distributions. At these settings one measured-input distribution reaches all ten target bands using at most 0.4074 of each target allowance. With local preparation pulses all ten target centres can be reached numerically when targets are used in this compatibility check. This ability to fit coexists with the broad ranges obtained before using the targets.

At 64 bins the full-window models can fit all 24 control and ten target bands together at all five offered schedules for either preparation, with either baseline. For the central window the counts are one of five schedules with measured input and five of five with local pulses, for either baseline. The ideal carrier misses at least one control band for every schedule and both preparations on these grids. Coarse bins can hide genuine freedom. At eight bins all the original three readout choices fail on the controls. Our positive examples also work as continuous, piecewise specified distributions with the stipulated truncated marginals. Negative grid results apply to the stated family. Finer or more concentrated pairings can give different results.

We checked the ideal carrier by a wider calculation. Allow the other detuning to have an arbitrary conditional distribution separately on each active line. A weighted combination of measured controls must then be bounded by its largest response anywhere on that interval. A dense grid bounds that maximum using the derivative bound 2πT for a normalized population difference over a sequence of duration T in µs, with frequency in MHz. This follows by removing the common phase from the detuning generator and bounding the change of the evolved observable. For measured input at 0.36 and 0.54 µs, the 1–2 controls alone need at least **1.0105 and 1.0187** times their repeat allowances. The computation covers ±7 standard deviations of the passive line. Other schedules and local preparation fail to give the same distribution-independent exclusion. The pulse evaluations use floating point. [Separating control combinations and interpolation allowances](carrier.csv) · [Derivation implemented in code](carrier.py)

## Does measuring the correlation or the entire echo fix the answer?

At 0.54 µs with the full raw window, fixing Pearson correlation to +0.75 still allows [−0.354,+0.527] for the 1−i2 gap with measured input, and [−0.761,+0.906] with local preparation pulses. At +0.9638 the measured-input model fails the controls on this grid. Local pulses admit controls and allow [−0.270,+0.492], although no one distribution reaches all ten target bands at that correlation. Setting the correlation to zero permits both signs and a simultaneous fit for both preparations. Zero correlation permits dependence between the two frequencies. [Fixed-correlation results](control_bounds.csv)

The archived Fig. 2c cross echo tests more than the covariance. Its 0–1 half pulse excites a known fraction s(d₀₁), and the subsequent echo detects transition 1–2. At every value of d₁₂ we required the conditional mean of s to equal its independently broadened value. The condition is exact within our cell family because the conditional mixture is constant throughout each 1–2 quantile bin. It fixes the entire predicted complex echo in this pulse model at every time. The other three Fig. 2c channels manipulate and read the 0–1 transition alone in this preparation.

For the deposited pair we used local preparation pulses, raw full-window QFT detection, 0.54 µs pulse centres and zero Pearson correlation. At least 0.5% of each distribution is an independent background. Both predictions share all 24 control values and the other nine future readings. We required those 33 common values to lie within 99.5% of the archived repeat bands and set B on 1−i2 to its measured centre. We used those nine future readings only in this retrospective diagnostic that withholds A. The larger ranges in the table above use none of the ten.

| Reading on 1−i2 | Measured | First distribution | Second distribution |
| --- | ---: | ---: | ---: |
| Route A | 0.04690 ± 0.09848 | 0.14020 | 0.33593 |
| Route B | 0.23806 ± 0.04394 | 0.23806 | 0.23806 |
| A − B | −0.19116 ± 0.14241 | −0.09786 | +0.09786 |

A second numerical integration changed these 34 predictions by at most 8.1 × 10⁻¹². The maximum difference between the two distributions on the 33 common readings was 8.6 × 10⁻¹² on replay. A stricter population-density floor, 10% independent background with 98% of the repeat bands, also permits a sign reversal, with gaps −0.0471 and +0.0331. With measured-input preparation, the entire echo, zero correlation and identical other predictions still permit opposite signs before anchoring the nine targets. The more stringent construction that also anchors those nine and B's centre was infeasible on the 64-bin grid for that preparation. [Construction](indistinguishable.py) · [Higher-order replay](verify.py) · [Separate test allowing the other nine readings to vary within their bands](remaining.csv)

The two spectra predict the same time trace to within 1.4 × 10⁻¹⁴ in peak-normalized units. To check that against observations, we estimated baseline and noise using even samples after 6 µs, and fitted time origin and receiver gain on even samples through 5 µs. On all **256 reserved odd samples**, RMS is 0.0320 for magnitude and 0.0592 for complex amplitude with conjugated receiver convention. The other convention gives 0.0661. On the 63 early odd samples the values are 0.0438, 0.0654 and 0.0882 respectively. The two distributions share these experimental residuals. The late samples contain mostly receiver noise. [All 512 complex samples and reconstructions](echo_trace.csv) · [Waveform scores](echo_scores.csv) · [Full echo calculation](echo.py)

We repeated the entire-echo test at a **fixed positive correlation of +0.75** using local preparation pulses. Here the reference specifies the half-pulse excitation in each detected bin from a Gaussian dependence with that correlation. Both alternatives share that binned excitation and hence the same continuous predicted echo within their pair. With B fixed at its measured centre and the other eight targets in band, A can be **0.11987 or 0.35625**, giving gaps −0.11819 and +0.11819. On independent reintegration, their 33 common readings differ by at most 1.1 × 10⁻¹¹. Across all 512 echo samples the two complex predictions differ by less than 6 × 10⁻¹⁵ in peak-normalized units. On reserved odd samples the shared magnitude RMS is 0.0321, and the conjugated complex RMS is 0.0591. Absolute pulse spacing and receiver window retain the same assumptions as in the zero-correlation example. [Positive-correlation witnesses](correlated_ensembles.json) · [Second full waveform score](correlated_echo_scores.csv)

## What would identify the missing information?

On a finite grid, two distributions differ by a table whose row sums, column sums and all common measured responses vanish. A new observable is determined whenever its cell-response table is a linear combination of those known tables. With a strictly positive feasible distribution and exact equality constraints this is also necessary: any direction orthogonal to the known tables can be added and subtracted a small amount while preserving positivity. At boundaries or with measurement intervals the linear programs directly bound the permitted change. This gives an observable-specific way to test a proposed simplification. It holds for a static present state and uses ordinary quantum dynamics. The clock, preparation and detector remain physical inputs.

We tested a prospective scan using a 5 µs square π pulse on 0–1 and a calibrated Gaussian acceptance of 0.10 MHz standard deviation on 1–2. The observable is the transferred fraction among the selected molecules. For 25 choices with offsets −0.5 to +0.5 MHz in 0.25 MHz steps, the two deposited distributions differ most with pump offset −0.25 MHz and probe offset −0.50 MHz. They predict **0.2479 and 0.0468** respectively, in the order of the positive and negative gap. With the original half pulse and the same detector settings the predictions agree. These are prospective values under the assumed instrument response. [Forecasts for both distributions](probe.csv)

A measurement separating two examples can still leave other pairings possible. We therefore held all 33 common readings exactly fixed at the witness values, kept zero correlation and the entire current cross echo, and computed the gap range that would remain for hypothetical scan outcomes from each example. Even all 25 noiseless settings in that square leave [−0.0621,+0.1001] for the positive example and [−0.1105,+0.0624] for the negative example. Extending both axes to ±1 MHz at the same spacing gives 81 settings. Even with noiseless prospective readings the intervals are [−0.0183,+0.1000] and [−0.1088,+0.0295]. With an illustrative ±0.01 absolute allowance on each of the 81 future readings they widen to [−0.0636,+0.1003] and [−0.1112,+0.0661]. This favourable test already assumes the receiver, timing, preparation, marginals and existing signals are known. Any experimental design should be scored on the remaining range, including realistic errors, before declaring that it can close the molecular loop. [Prospective design calculation](design.py) · [Remaining ranges](design.csv)

The [test with all 83 available controls](../phase_cycle/README.md) finds that each of the four distributions above misses additional archived readings. A different assumed timing and receiver admit pairs that agree on all 83 and the entire echo. Changing the phase of a single pulse provides an independent way to determine the missing reading.

## Scope and reproduction

Marginal widths, carrier offsets and input reconstruction are taken from the earlier study and held fixed. The reconstruction assigns zero to missing input coherences. The alternative pulse preparation starts from a homogeneous effective |0⟩. Both neglect relaxation and RF amplitude dispersion during the Fourier sequence. Allowances cover the inherited 84-output family under the earlier fixed calibration and Gaussian-repeat assumptions. They exclude systematic errors, uncertainty in input tomography and instrument drift. The two constructed pairings show what these assumptions permit. Inferring the crystal’s microscopic distribution would require additional measurements. [Calibration and original sensitivity scan](../broadening/README.md) · [Source data and credit to Rubín-Osanz and colleagues](https://zenodo.org/records/18741561)

Run from the project root. The mixture check runs offline with the standard library. The integrations and optimization use NumPy and SciPy, and the figure uses Matplotlib.

```sh
python3 -S -m simulator check --case molecular-mixed-input --table
m=foundations.local_dynamics.motion_phase.molecular_qutrit.pairing
out=build/molecular-pairing-replay
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m "$m.receiver" --out "$out"
python3 -m "$m.response" --bins 64 --order 10 --out "$out/grid"
python3 -m "$m.bounds" --grid "$out/grid" --bins 8 16 32 64 --out "$out/free"
python3 -m "$m.bounds" --grid "$out/grid" --bins 64 --modes window --schedule center-0.54 --corr 0 0.75 0.9638 --out "$out/fixed"
python3 -m "$m.carrier" --out "$out"
python3 -m "$m.remaining" --grid "$out/grid" --out "$out"
python3 -m "$m.indistinguishable" --grid "$out/grid" --bins 64 --echo --anchor-nine --corr 0 --background 0.005 --band-fraction 0.995 --out "$out/example"
pair=foundations/local_dynamics/motion_phase/molecular_qutrit/pairing/paired_ensembles.json
python3 -m "$m.echo" --pair "$pair" --out "$out"
python3 -m "$m.probe" --pair "$pair" --out "$out/probe.csv"
python3 -m "$m.design" --pair "$pair" --grid "$out/grid" --out "$out/design.csv"
python3 -m "$m.response" --bins 64 --order 14 --out "$out/finer"
python3 -m "$m.verify" --pair "$pair" --grid "$out/finer" --out "$out/replay.csv"
python3 -m unittest "$m.test_pairing"
python3 -m "$m.figure" --out "$out/pairings.png"
```

The smaller original-window grids were also integrated separately at 32 bins and order 8 before repeating at 64 bins and order 10. Comparison against order 14 at 64 bins changes the largest original-window cell coefficient across all schedules by 1.3 × 10⁻⁷ or less. These are numerical accuracy checks. The frequency bins have no assigned fundamental physical size.
