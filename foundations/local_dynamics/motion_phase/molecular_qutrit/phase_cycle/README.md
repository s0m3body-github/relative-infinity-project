# Predicting a population reading from three other pulse phases

Rubín-Osanz and colleagues used two pulse sequences, A and B, for the same three-level Fourier transform on a ytterbium molecule. On the input (|1⟩ − i|2⟩)/√2, their native measurements of the same logical population difference gave A = 0.04690 and B = 0.23806. The measured ordering is A < B. Can we predict that ordering while withholding A? [Molecular experiment and pulse table](https://arxiv.org/abs/2512.15611) · [Authors’ data](https://zenodo.org/records/18741561)

**The other 83 archived outputs leave the sign open. Three suitably chosen pulse phases per route would determine it to a calculable precision.** The same reconstruction predicts independent measurements on a calcium ion. This closes a finite relation between controls and readouts, conditional on single-transition phase control and a common linear detector. The three off-target molecular settings have yet to be measured. Both Hajduch’s adopted local rotations and conventional quantum mechanics give this relation.

![Calcium population measurements and predictions for two pairs of model crystals](phase_cycle.png)

In the calcium panels the shaded phase interval was held out in full. Three diamonds per scan set the predictions. On the right each coloured pair represents two synthetic crystals with the same correlation and common control readings. The black error bar is the molecular A−B repeat allowance under the archived calibration.

## What the archive already decides

We added all 50 remaining refocused native readings to the earlier 33 controls. The 83 comprise 24 unrefocused controls and 59 refocused populations and quadratures. Only A’s native 1–2 population difference for the selected input was withheld. A and B use different native transitions and different thermal calibrations. The authors store each coherence with an additional rotation before a Hahn echo. We included these rotations, both observed quadratures, the original 84-channel simultaneous repeat allowances, both input prescriptions, all five timings and all five receiver models. The line widths and carrier offsets come from the earlier thermal calibration. Each common 64 × 64 table of nonnegative frequency-pair masses has the two calibrated marginals. Within each rectangle the two truncated Gaussian densities factorize. [Archive calculation](archive.py) · [All 50 fits and gap intervals](archive_bounds.csv) · [Earlier calibration and limitations](../broadening/README.md)

* At the previous 0.54 µs centre spacing and full rectangular window, the four earlier example crystals miss 15–20 of the 83 repeat bands. Even the best unrestricted pairing for local pulse preparation needs **1.122 times** the repeat allowances. Assigning the same measured input to every molecule needs **1.438 times**. For example, on A’s imaginary 1–2 coherence for basis input 0 the four forecasts span 0.422–0.621, against 0.28565 ± 0.05067. [Every signed residual for the original examples](witness_residuals.csv)
* Eight of the 50 configurations admit all 83 control bands. All eight use local preparation pulses and all eight still permit either sign. Across the 25 configurations with common measured input the smallest allowance multiplier is 1.0594. These are finite-grid results for the tested models of the apparatus. Unknown pulse timing, receiver calibration, RF inhomogeneity and common systematic errors limit their physical interpretation.
* At 1.08 µs centre spacing, using the full receiver window with late baseline subtraction, imposing zero correlation and the earlier full cross-echo profile still permits A−B from **−0.29960 to +0.17969**. At correlation +0.75 with its own echo profile the interval is **−0.16801 to +0.07832**. This conditioning fixes the predicted time trace associated with each earlier reference profile, which has experimental residuals of its own. [Full-echo bounds at every previously feasible setting](echo_bounds.csv)

We went further by requiring two crystals to produce the **same predictions** for all 83 controls, with B at its measured centre. Each crystal includes at least a 0.1% independent background. The predictions above and below zero were obtained without constraining A. The 1.08 µs receiver configuration was selected for this existence test because it fits the control bands. Its timing and Fourier window remain physical assumptions.

| Fixed correlation | A on lower branch | Common B | A on upper branch | Two values of A−B |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.14171 | 0.23806 | 0.33442 | −0.09636, +0.09636 |
| +0.75 | 0.21773 | 0.23806 | 0.25839 | −0.02033, +0.02033 |

Increasing within-bin integration from order 10 to 14 gives a maximum difference below 4.2 × 10⁻¹⁰ between each pair’s 83 common predictions. Every control remains within 0.996 of its repeat allowance. The two predicted complex echoes within each pair differ by less than 8 × 10⁻¹⁴ on the 512 acquisition times. On the 256 reserved odd samples the shared magnitude RMS is 0.0320 and 0.0321 for the two correlations. Adding the held-out A allowance of ±0.09848 admits only the lower branch of the displayed zero-correlation pair. Neither member of the displayed +0.75 pair reaches that individual band. Other crystals can have the same correlation. [Zero-correlation pair](twins-0.0.json) · [Positive-correlation pair](twins-0.75.json) · [All 84 predictions and signed residuals](twins_replay.csv) · [Echo replay](echo_scores.csv)

## What changes when one pulse phase changes?

Let θ be the phase offset of one drive relative to its published setting, and let Q project onto its rephased level. An isolated driven transition has Uθ = Dθ U₀ Dθ†, with Dθ = I − Q + exp(iθ)Q. This follows by rephasing the driven off-diagonal matrix element. Detuning, pulse shape and diagonal free waits can be arbitrary if this covariance holds. The sign of θ must be consistent across settings. For each fixed molecular environment the rest of the route and the signed receiver define a linear measurement.

| Phase changed | Condition | Highest harmonic of θ | Off-target settings sufficient |
| --- | --- | ---: | ---: |
| Last preparation pulse on 1–2 | Pre-pulse state commutes with the projector onto level 2. The preceding 0–1 preparation can be imperfect. | 1 | 3 |
| Last applied pulse before population readout | The effective population detector commutes with the rephasing projector. Any pre-pulse state is allowed. | 1 | 3 |
| Interior pulse, tested at Fourier pulse 7 | One addressed transition, with arbitrary input and later readout. | 2 | 5 |

For preparation the initial commutation leaves just DθρDθ† after the changed pulse. For terminal readout, cyclicity of the trace and detector commutation put just Dθ†ρDθ against a fixed analyzer. Either expression is linear in 1, cos θ and sin θ. Any common linear weighted sum over molecules preserves this property, including a signed Fourier receiver. It also survives common phase-independent evolution before or after the rephased state. Assigning one measured input density matrix to every molecule at zero phase does not establish how a changed preparation rotates that state. Terminal readout avoids this extra premise.

In the molecular calculation terminal means **pulse 18**, on 1–2 for A and 0–1 for B. Tomography sampled the state before the separately drawn final swap, pulse 19. Pulse 18 is nominally a π rotation. At exact resonance with a perfect π area its phase cannot change the measured population. For such a molecule a terminal scan merely repeats its population result. A preparation scan retains a physically different control. A phase-dependent receiver gain, rephased detection reference, changed ensemble or phase-dependent excitation of additional transitions can invalidate the transfer. Taking the magnitude of a signed echo can also introduce extra harmonics.

For a general interior pulse, Uθ has windings 0 and ±1. The quadratic measurement can contain windings up to ±2. A two-level example makes the distinction measurable. Prepare spin along x, apply a π rotation with variable equatorial phase, then measure x. The response is cos(2θ). The three-setting rule below gives −1 at zero phase where the true answer is +1. In the full molecular pulse simulation the same false restriction gives +0.00679 for one interior-pulse gap whose true value is +0.02033. The five-setting rule recovers all four simulated gaps. [Phase-offset forecasts for every placement and pair](phase_readings.csv) · [Full sequence cross-checks](test_transfer.py)

## Three readings and a sharp error budget

Write R(θ) for one route’s signed population reading. For a first-harmonic signal the symmetric pair at ±60° cancels its sine component. Combining it with a half turn gives exactly

**R(0) = [2R(+60°) + 2R(−60°) − R(180°)] / 3.**

The three real coefficients of the complete phase scan describe how this particular preparation and detector respond. For this one prediction only the symmetric mean and the half-turn reading are needed. Two arbitrary off-target phases cannot determine R(0) for a generic first harmonic. A line through their two distinct points on the unit circle gives a linear function of (cos θ, sin θ) that vanishes there and is nonzero at the target.

We chose a **60° exclusion** around zero so the proposed controls make a substantial change to the apparatus. With simultaneous absolute error at most ε per reading, the worst-case error in one route is 5ε/3 and in A−B it is 10ε/3 when both routes are cycled. The one-route factor is optimal for the entire allowed arc. The function ε(1 + 4 cos θ)/3 lies within ±ε on every allowed phase and attains 5ε/3 at zero. Its two signs are indistinguishable given uniformly bounded errors. This sharpness is for the unrestricted harmonic response class, or small errors around an interior physical signal. Repeating measurements can reduce their statistical bands. If the individual bands differ, use the absolute coefficient of each reading separately, including B’s own band if B is taken from the archive. For example, with equal per-reading bands the smaller illustrative gap of 0.02033 requires ε below **0.00610** to guarantee the sign of a centred two-route forecast. A real decision requires its measured forecast interval to exclude zero.

For two harmonics, use symmetric pairs at ±60° and ±arccos(−1/4) ≈ ±104.48°, plus 180°. Let H and M be the two pair means in that order and L be the half-turn reading. Then **R(0) = (20H − 16M + 5L)/9**. The error factor is 41/9 per route. Symmetrizing reduces the response to a degree-two polynomial in x = cos θ. Interpolating on x = −1, −1/4, 1/2 gives the displayed rational weights. On the allowed interval the polynomial 2[(4x+1)/3]²−1 has absolute value at most one and reaches 41/9 at x=1. Four distinct off-target phases can be zeros of a degree-two trigonometric polynomial nonzero at zero, as seen by multiplying the four half-angle sine factors. Thus five are generically necessary. With a 90° exclusion, the corresponding optimal error factors rise to 3 and 17. [Exact rational weights and bounds](design.py)

Reserve ±90° as independent diagnostics. A first harmonic predicts their mean to be (2H+L)/3, and their difference multiplied by sin 60° to equal R(+60°)−R(−60°). The five-setting rule also leaves both of these settings unused for the interior-pulse test. Interleave phases and routes with common timing, references and fixed signed Fourier extraction. Retain the separately acquired original zero-phase A reading for the final comparison. Agreement on a finite diagnostic set can bound errors at those settings; extending the harmonic law to arbitrary settings still uses the physical pulse and detector assumptions.

## An independent check on a calcium ion

Fallek et al. varied the phase of a final π/2 rotation and measured the S₁/₂ population of a single ⁴⁰Ca⁺ ion. One run used a stationary delay and the other included re-cooling and transport. Figure 4b gives 51 markers per run with 68% binomial intervals. The numerical shot counts are available from the authors on request. We recovered the marker centres and visible error envelopes from their original figure image. Only the phase positions were used to select the three calibration points per scan. We reserved every point within 60° of the phase nearest zero. From outside that arc we took the closest available settings to −60°, +60°, and 180° relative to its centre. The actual grid differs from those ideal angles; the calculation uses its measured positions and trigonometric interpolation. [Primary paper and Fig. 4b](https://doi.org/10.1038/s41467-024-45232-z) · [Authors’ figure source](https://arxiv.org/src/2309.02581v2) · [Recovered points and envelopes](calcium_fig4b.csv)

| Test | Stationary delay RMS | Transport and re-cooling RMS |
| --- | ---: | ---: |
| Three-setting reconstruction, all 48 held out per scan | 0.01994 | 0.02356 |
| Published Ramsey form with fixed one-half offset, same calibration and 48 targets | 0.03013 | 0.03220 |
| Constant equal to the three-setting mean, same targets | 0.33676 | 0.33961 |
| Three-setting reconstruction, 17 reserved central points per scan | 0.01399 | 0.02302 |
| Fixed-offset reference, same 17 central points | 0.03403 | 0.01830 |

On each scan, 47 of 48 held-out marker envelopes overlap the envelope propagated from the three calibration readings. The two exceptions have signed prediction-minus-observation residuals +0.04096 (delay) and −0.04942 (transport). The envelopes include the visible marker where it hides the error bar and one pixel of vertical digitization allowance. They do not supply joint statistical coverage. The 48 predictions in each scan share three noisy calibration readings. One horizontal pixel corresponds to 0.0126 rad, and one vertical pixel to 0.00294 in population. We kept both signs and used the free offset in the transfer rule, so that comparison has one more parameter than the authors’ fixed-offset benchmark. Ordinary quantum mechanics with a free detector offset gives the same three-setting law. The ion results test terminal phase transfer on a different apparatus. [Every calibration, forecast and signed residual](calcium_forecasts.csv) · [Digitization](digitize.py) · [Offline measurement case](../../../../../simulator/README.md)

The [molecular phase scans and receiver calculation](../phase_scan/README.md) test the relation on archived RbCs populations and two-molecule parity, then size the independent ytterbium experiment using measured control noise. The same five proposed phase settings can correct the zero-phase forecast if a second harmonic is present.

## Reproduction

Run from the project root. The exact design and the simulator use the standard library. The grid calculations use NumPy and SciPy. Figure extraction uses Pillow and the research plot uses Matplotlib.

```sh
m=foundations.local_dynamics.motion_phase.molecular_qutrit.phase_cycle
study=foundations/local_dynamics/motion_phase/molecular_qutrit/phase_cycle
out=build/molecular-phase-cycle-replay
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -S -m unittest simulator.test_molecular_phase_cycle
python3 -m unittest "$m.test_transfer"
python3 -S -m simulator check --case calcium-ion-phase-cycle --table
python3 -m "$m.archive" --out "$out/grid" --order 10
python3 -m "$m.archive" --out "$out/grid" --score
python3 -m "$m.echo" --grid "$out/grid"
for corr in 0 .75; do
    python3 -m "$m.twins" --grid "$out/grid" --out "$out/pairs" --corr "$corr" --anchor-b
done
python3 -m "$m.archive" --out "$out/refined" --schedule center-1.08 --modes window-late --order 14
python3 -m "$m.verify" --grid "$out/refined" --pairs "$study" --out "$out/saved"
python3 -m "$m.verify" --grid "$out/refined" --pairs "$out/pairs" --out "$out/rebuilt"
python3 -m "$m.transfer" --twins "$study" --out "$out/phase_readings.csv" --order 12
curl -fsSL https://arxiv.org/src/2309.02581v2 -o "$out/fallek-source.tar"
tar xOf "$out/fallek-source.tar" RamseyFringe.png > "$out/RamseyFringe.png"
python3 -m "$m.digitize" --png "$out/RamseyFringe.png" --out "$out/calcium_fig4b.csv"
python3 -S -m "$m.calcium" --out "$out/calcium_forecasts.csv"
python3 -m "$m.figure" --replay "$out/saved/twins_replay.csv" --out "$out/phase_cycle.png"
```
