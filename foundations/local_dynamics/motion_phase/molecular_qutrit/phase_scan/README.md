# Which phase does a molecular measurement see?

**A molecule count and a two-molecule parity measurement can each be predicted from three phase readings. They use different arguments of the same sinusoid.** The count oscillates once as the readout phase turns through 360°. Under a common ideal quarter-turn, parity can oscillate twice. Two archived rubidium–caesium experiments let us test that distinction. On the count test, 35 of 38 scans pass our full criterion. Both parity scans favour the doubled phase. This result uses the local rotations adopted in Hajduch and in standard quantum mechanics. The molecular-state dynamics that set each curve’s coefficients remain physical inputs. [Population experiment](https://doi.org/10.1038/s41567-023-02328-5) · [Pair experiment](https://doi.org/10.1038/s41586-024-08365-1)

For the ytterbium crystal, the acquisition and analysis protocol can be run before taking new data. Five phase settings per route give a primary prediction, two checks on its assumptions, and an alternative prediction exact through the second harmonic. For an A−B difference of 0.02033, our independent-noise design requires **30 mirrored blocks, or 600 integrated science echoes**, for the first-harmonic result at 90% power. Actual timing, noise and the relative stability of the receivers need measuring. The ytterbium deposition contains one thermal calibration scalar on each transition and no scan of those five settings. [Ytterbium archive](https://zenodo.org/records/18741561) · [Previous held-out molecular prediction](../phase_cycle/README.md)

![Population forecast errors by scan and two archived molecular parity curves](phase_scan.png)

Points below the diagonal have smaller count errors with phase included. In the parity panels diamonds give the three calibration readings. Squares give the two extra readings used by the general five-setting comparison. The central shaded arc was reserved in full. Bars show the published asymmetric uncertainties.

## Why two molecules change the phase rule

For an isolated driven transition followed by a fixed population detector, the signed output has the form c + u cos θ + v sin θ. One can sum that expression over molecules with different detunings, phases and weights. If the readout pulse acts separately on each molecule, a sum of individual population detectors still has that form for an initially correlated ensemble. Interactions during the pulse, changes in the sampled population, and nonlinear processing are additional physical assumptions.

For pair parity the operator measured after identical ideal π/2 analysis rotations is M(θ) ⊗ M(θ), where M(θ) is an equatorial spin component. Choosing the transverse axes to absorb a fixed phase convention gives M(θ) = X cos θ + Y sin θ. Its product has an offset proportional to ⟨XX + YY⟩, a cosine at 2θ proportional to ⟨XX − YY⟩ and a sine at 2θ proportional to ⟨XY + YX⟩. Each coefficient has a factor 1/2. This identity holds for any two-spin density matrix under the stated local analysis pulses. A product state can also generate a second harmonic. The entanglement fidelity reported by the experimentalists uses additional measurements. A residual longitudinal component in the analyzer can allow a first harmonic in parity. [Experimental definition of parity and readout pulses](https://doi.org/10.1038/s41586-024-08365-1)

## The gas of molecules

Gregory and colleagues scanned the relative phase of the final microwave pulse at fixed hold time and preparation. Their Fig. 4 archive retains 1,063 individual detected molecule numbers on 38 scans, across four state pairs with several hold times and echo choices. The estimate from absorption imaging can be fractional. There are 96 exact zero values. We retained them and all unequal repeat counts. For each scan separately, we used −90°, +90° and the half-turn for calibration. The two measured endpoints −180° and +180° represent the same phase and contribute all their repeats. This is the closest design on the available grid satisfying the earlier 60° exclusion. The calibration carries no data from the central arc. [Gregory et al. data](https://doi.org/10.15128/r19593tv218)

Those settings predict five other phase means per scan. At zero phase the prediction reduces to R(−90°) + R(+90°) − R(180°). We also evaluated the conventional free-offset Ramsey sinusoid independently on the same three readings. It gives the same forecast. The authors’ whole-scan fitted contrast was excluded from both calculations.

| Independent targets | Phase forecast RMS | Constant forecast RMS |
| --- | ---: | ---: |
| All 190 held-out means, representing 590 raw readings | 176.1 molecules | 739.8 molecules |
| Central arc at −45°, 0° and +45°, 114 means | 198.1 | 895.3 |
| Zero phase alone, 38 means | 236.0 | 1,024.0 |

The original criterion requires lower RMS than the three-control constant both over each full holdout and over its central arc. **Three scans fail that criterion.** The (0,5)+(1,5) echo at 120 ms and the (0,5)+(2,7) scan at 700 ms miss on both comparisons. The (0,5)+(2,7) scan at 275 ms misses on the central arc alone, with RMS 668 versus 649 molecules. Adding the two off-arc phases at ±135° to the calibration leaves the three central points reserved. Central RMS falls to 188.0, and the 120 ms and 700 ms misses persist against the expanded constant. Four original predicted means fall below zero, the lowest at −75.2 molecules. The signed residuals retain these extrapolations. [Original count forecasts](count_forecasts.csv) · [Extra control comparison](extra_controls.csv)

For each reserved mean we report its repeat standard error and the residual standard error after propagating the independent control-mean variances. Twenty-one of 190 residuals exceed twice their estimated standard error. These are small repeat groups, some with identical zero values. The predictions reuse controls within each scan. This diagnostic has no simultaneous coverage guarantee. The study also deposited five Fig. 2c phase scans across trap detunings as means with one-sigma uncertainties. With the same split they give RMS 256.3 versus 491.8 molecules across 25 targets. The +0.15 GHz scan misses both criteria. We keep this separate from the Fig. 4 repeat-level analysis. [Detuning results](detuning_forecasts.csv) · [Files and calculation](scans.py)

## The trapped pairs

Ruttley and colleagues measured postselected pair parity after spin-exchange preparation and after direct microwave preparation. Both experiments vary the last readout phase. We used the numerical observations, phases and separate upper and lower errors in published Fig. 3e and 3f. A three-setting prediction uses the closest allowed phases to −60°, +60° and 180°, substitutes 2θ in the interpolation, and allows a free offset. The competing one-turn prediction uses exactly the same controls. The five-setting comparison adds phases near ±104.48° and admits both first and second harmonics. All three are scored on the same remaining observations. The standard apparatus reference uses linear interpolation of the authors’ deposited SIM curve. That curve uses their apparatus modelling and phase conventions. Its calibration differs from our three readings. The archived full-data FIT curve is excluded. [Ruttley et al. data](https://doi.org/10.15128/r1bv73c047f)

| Full common holdout | Three settings, θ | Three settings, 2θ | Five settings, both harmonics | Published simulation |
| --- | ---: | ---: | ---: | ---: |
| Spin exchange, 20 parities | 0.885 | 0.318 | 0.430 | 0.128 |
| Direct microwave, 17 parities | 1.332 | 0.109 | 0.239 | 0.122 |

The cells give RMS in parity units. The doubled-phase rule wins over the single-turn rule on both central arcs as well. The spin-exchange zero-phase forecast is 0.373 against 0.0625 measured, a signed miss of +0.311. The direct-preparation forecast is −0.831 against −0.797. With the two extra calibration phases returned to the doubled-phase holdout, the RMS values are 0.311 across 22 and 0.112 across 19. All pointwise signed residuals and the experimental uncertainties are available. [Parity readings and forecasts](parity_forecasts.csv)

A half-turn can repeat the zero-phase signal in the doubled-phase model. We tested the transfer again after removing that shortcut. Calibration now requires both θ and 2θ, wrapped onto the circle, to be at least 60° from zero. We used all eligible observations, with equal weights and identical settings for each candidate. On the 14 remaining spin-exchange observations the doubled-phase, single-turn and full two-harmonic RMS values are **0.161, 0.722 and 0.347**. On the 13 direct-preparation observations they are **0.303, 1.441 and 0.532**. The stricter calibration worsens the direct-preparation zero-phase error to 0.296. The data support the harmonic choice more strongly than they support uniform accuracy at a particular phase. [Both exclusions and all signed residuals](alias.csv)

## An executable ytterbium measurement

Use the (|1⟩ − i|2⟩)/√2 preparation on each route and measure its native signed population echo. A and B have different carrier frequencies. For the primary terminal-pulse test, change the phase of manipulation pulse **18** relative to its published setting and hold the Hahn readout fixed. Keep the same physical time window, linear Fourier projection and normalization through the run. The same schedule can separately test the final preparation pulse, or the interior pulse with the second-order estimator. Each placement needs its own acquisition and uncertainty budget. Keep original zero-phase A out of calibration and open it only after computing the forecast. [Molecular methods](https://doi.org/10.1038/s41467-026-72390-z)

Let H be the mean at ±60°, D the mean at ±90°, and L the reading at 180°. Each route gives two forecasts of its original population.

| Observable | Formula |
| --- | --- |
| First-harmonic prediction | R₁ = (4H − L)/3 |
| Check from the two unused quadrature phases | E = (2H + L)/3 − D |
| Prediction allowing a second harmonic | R₂ = R₁ + 2E = (8H + L)/3 − 2D |

Symmetric phase pairs cancel all sine components. A signal through second order is then a quadratic in cos θ, known at 1/2, 0 and −1. Evaluating it at 1 gives R₂. The odd diagnostic is R(+60°) − R(−60°) − sin(60°)[R(+90°) − R(−90°)]. The single-harmonic model predicts both diagnostics vanish on each route. Arbitrary higher harmonics remain a real limitation. For x = cos θ the cubic (x+1)x(x−1/2) is zero at all five controls and one at the target. Small multiples can be added to a physical probability centred at 1/2. [Finite weights and schedule](acquisition.py) · [Executable counterexample](../../../../../simulator/test_molecular_phase_scan.py)

One block contains 20 equal-duration science integrations. Interleave A and B at each of the five settings, then take the ten integrations in reverse order. Record the physical integration centres. The two observations of each setting have the same midpoint as every other setting. An additive drift affine in time therefore contributes its midpoint value to every mean on that route. A different constant baseline on each receiver still affects A−B. The mirror also balances affine gain drift for a stable signal on each setting. Unequal integration spacing, nonlinear drift or a change of state between settings needs independent monitoring. The published tomography averaged 1,000 acquisitions for each integrated echo. The table counts integrations and excludes extra thermal and blank measurements. [Acquisition and block analysis](assay.py)

### Precision from archived repeats

For the primary noise estimate we used only the **four other input preparations**, pooling within-preparation variances on the relevant native channel separately for each route. Each variance has 16 degrees of freedom. The estimated single-integration standard deviations are 0.02606 on A and 0.03823 on B. The five-repeat sample on the disputed preparation gives smaller values, especially on B. It is included only as a retrospective sensitivity check. The numbers below assume the old calibration, comparable single-integration noise at new phases, and independent normally distributed block contrasts.

| Intended magnitude of A−B | Blocks for first harmonic, independent integrations | Blocks for first harmonic, arbitrary within-block correlations |
| ---: | ---: | ---: |
| 0.19116, size of the measured central difference | 3 | 6 |
| 0.09636, larger constructed gap | 4 | 16 |
| 0.02033, smaller constructed gap | 30 | 294 |

These are the minimum fixed sample sizes for a 90% probability that a two-sided 95% Student interval lies entirely on the true side of zero. We use the noncentral t distribution, then verify the preceding block count misses the power target. With independent integrations the block variance is (sA² + sB²) Σw²/2, since each phase is repeated twice. Without a within-block covariance model the standard deviation is bounded by (sA + sB) Σ|w|, conditional on the adopted marginal variances. Neither calculation removes between-block correlations or persistent biases. Assuming a common variance across the four inputs within each route, simultaneous upper pilot variances from the two chi-squared limits give a second sensitivity check. Under those larger variances, the small-gap counts rise to **65 or 678 blocks**. For the same small gap a second-harmonic prediction requires **157 blocks** with independent integrations and typical pilot noise if it is the predeclared sole primary at 95%. The supplied scorer treats it as a secondary comparison with a 99% interval, requiring **222 blocks** at the same planned power. [All power scenarios](power.csv) · [Calculation](precision.py)

### Receiver drift and reference readings

The project’s signed gap has the same sign as **1.083 a T₀₁ − b T₁₂**, where a and b are the two raw route forecasts and T₀₁ and T₁₂ are the positive thermal references. This follows directly by clearing denominators in the archived normalization. The common positive pseudo-pure-state scale cancels from the sign. We found one deposited thermal scalar per transition, so the record supplies no repeat variance for their ratio. Keeping that calibration fixed does not measure receiver drift. [Original normalization](../records.py)

For the two model crystals with |A−B| = 0.02033, multiplying A alone by **0.9213** on the positive branch or **1.0934** on the negative branch reaches a tie. Gains that vary by phase can be more damaging. If the two channels at all settings have separate unknown fractional gain errors bounded by η about one, the largest possible gap error is η Σ|w|(|Aθ|+|Bθ|). Alignment of the error signs attains this bound. For the terminal-pulse forecasts a tie becomes possible at **2.61% or 2.85%**. For the interior-pulse second-order forecast the thresholds fall to 0.58% and 0.60%. These are sensitivities of explicit model crystals. We have no measurement of such a drift in the deposited experiment. [Thresholds for every placement and both crystal pairs](receiver.csv)

A future complex receiver can remove an arbitrary phase rotation, gain and baseline common to a science echo S, a thermal echo T and a blank D. Use the signed real part of (S−D)/(T−D). All three must use the same receiver response, carrier and window, and the thermal reference must define the intended phase axis. References bracketing the science echo symmetrically can reconstruct their midpoint values under affine drift. A thermal and blank before and after each science integration increase the acquisition count fivefold if none are shared. Their noise is additional to the 30-block estimate.

The scorer also accepts absolute error disks on each complex reading. Write ẑ = (S−D)/(T−D) for the observed ratio and εS, εT, εD for the three radii. Provided |T−D| exceeds εT + εD, an outward bound for the absolute error of the signed ratio is

```text
[εS + |ẑ| εT + |ẑ−1| εD] / [|T−D| − εT − εD].
```

This retains the shared blank in the numerator. The computation uses rational arithmetic and outward square-root bounds. It reports a block's worst-case instrument error separately from sampling uncertainty. Disk coverage must be established for the actual measurements. Noise in a weak reference can bias a ratio. Quadrature-dependent distortion, changes between the science and reference acquisitions, and an incorrectly prepared reference remain possible. The calibration is a mathematical instrument check. No same-setting complex triplets for the new phase scan were recovered. [Complex-reference calculation and sheet generator](receiver.py)

### Scoring a future run

Predeclare the placement, number of independent blocks, primary harmonic and signed Fourier convention. The supplied terminal-pulse scorer gives the first-order A−B its own two-sided 95% interval. It also gives five secondary contrasts simultaneous Bonferroni intervals at family level 95% under the block-normal assumption. These comprise the second-order gap and the two diagnostics for each route. A primary interval crossing zero leaves the ordering unresolved. Individual repeat errors, gain excursions and the second-order forecast should accompany any sign claim. Evidence of a broken harmonic assumption limits interpretation of the primary interval.

The signed-scalar sheet requires one measured thermal pair for each block. Repeat that block’s reference values on its 20 CSV lines. The scorer averages cross-products after division by one fixed positive archive scale. For varying references the resulting mean weights each physical gap by its calibration product. Interpreting it as a common physical sign assumes a stable preparation and sign across blocks and unbiased, matched references. The complex sheet instead uses per-slot science, thermal and blank I/Q values and their bounded uncertainties. The two exporters leave the measurement cells empty.

## Data and reproduction

Gregory et al.’s ZIP and the two figure CSVs from Ruttley et al. are copied from Durham University’s research data repository. Both deposits carry CC BY 4.0. We group the original measurements by scan, with no redigitization. The Gregory ZIP SHA-256 begins 7e691ce0956b. The Ruttley ZIP SHA-256 begins a4685b0e92c8. Its included files are the right-hand panel data from Fig. 3e and 3f. All score tables here are derived outputs. [Gregory archive](https://doi.org/10.15128/r19593tv218) · [Ruttley archive](https://doi.org/10.15128/r1bv73c047f) · [Licence](https://creativecommons.org/licenses/by/4.0/)

Run from the root. The fixture and exact estimators use the standard library. The power and extended fits use SciPy and NumPy, and the figure uses Matplotlib.

```sh
m=foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan
out=build/molecular-phase-scan-replay
mkdir -p "$out"
python3 -S -m "$m.scans" --out "$out"
python3 -m "$m.alias" --out "$out/alias.csv"
python3 -m "$m.population" --out "$out/extra_controls.csv"
python3 -m "$m.precision" --out "$out"
python3 -m "$m.figure" --out "$out/phase_scan.png"
python3 -S -m unittest simulator.test_molecular_phase_scan
python3 -S -m simulator check --case rbcs-parity-phase --table
python3 -S -m simulator check --case rbcs-population-phase --table
```

The population case reports the open measured gap. Generate one of the following sheets for a new run. Creating a sheet uses exclusive creation so that a completed acquisition cannot be overwritten.

```sh
python3 -S -m "$m.assay" --blank-blocks 30 --out "$out/signed-sheet.csv"
python3 -S -m "$m.receiver" --blank-blocks 30 --out "$out/complex-sheet.csv"
```

For completed signed rows use `python3 -m "$m.assay" --read "$out/signed-sheet.csv" --out "$out/result.csv"`. For complex data first run `python3 -S -m "$m.receiver" --read "$out/complex-sheet.csv" --out "$out/converted"` and pass the resulting `signed_echoes.csv` to the same assay. Keep `instrument_bounds.csv` alongside the sampling intervals.

The [Parma lab handoff](../receiver_cycle/lab_handoff.md) retains the original calibration and tests rotating the thermal reference alone and rotating both echo families on the same acquisition. The [four public receiver traces and signed-axis derivation](../receiver_cycle/README.md) identify when a single working receiver channel suffices.
