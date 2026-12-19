# From a local exchange to the probe reading

[Illustrated introduction](README.md) · [Research note](Hajduch-forward-change.pdf) · [Forward calculation](meter.py) · [Response calculation](study.py) · [Full numerical record](results.json)

We test whether forward exchanges and a specified observation rule can reproduce a signed weak measurement. We assume coherent amplitudes, Born probabilities, a measured population lifetime and the weak-meter correspondence of quantum optics. The excitation in a region is a nonnegative population. Its amplitude also carries phase. The distinction matters when waves recombine.

## A small example one can solve by hand

Use two indistinguishable alternatives with initial weights 2/3 and 1/3. Only the second stores an excitation for one tick. Give its pointer a small positive turn θ. Select a port whose overlap with the two amplitudes has opposite signs. The two port amplitudes in pointer coordinates are

```
T = (2 − exp(iθ))/3
S = √2 (1 + exp(iθ))/3
```

Here complex notation packages two real pointer coordinates. At θ = 0 the port probabilities are 1/9 and 8/9. As θ tends to zero the inferred changes in units of one tick approach −1 at T, +1/2 at S and +1/3 when both are included. An ordinary probability mixture would erase the cross term. In the coherent version the unselected reading is exactly the expected positive occupation in this limit. No later choice acts on the stored state. See `two_paths` and its test.

## Physical state and forward observation

1. Index the arriving field samples by the ticks of a laboratory reference. Subtract the empty-path travel time at each slice. The order along a slice and the order along the light path both advance. A negative coordinate relative to the pulse centre only denotes an earlier sample.
2. Use a Gaussian incident amplitude proportional to exp(−t²/(4σ²)), normalized to unit total intensity. Set one initially empty excitation memory per region and an empty, distinct side input. One resonant exchange rotates the memory and the coupled part of the incoming wave. Memory population decays in 26 ns in the absence of input. The relative wave sign follows from the orthogonal exchange matrix. See p. 3 of the note for the recurrence.
3. For N regions, couple a fraction r² = OD/(4N) of the entering intensity into the rotating pair. At exact resonance the steady forward amplitude factor of one cell is 1 − 2r². Thus the intensity through all cells approaches exp(−OD) at fixed optical depth. This ties the interaction to a separate optical calibration. We keep the finite-N difference. There is no per-row fitted coupling.
4. Rotate a two-component meter only while the excitation is present. Use the same nonnegative trapezoid weights for the selected and unselected records. In rotating coordinates the causal one-pole filter in `meter.cascade` implements m[n] = R(θ[n]) (d m[n−1] + l r x[n−1]). No final-state input enters. Squaring the two analyzer projections gives positive probabilities. With g = 10⁻⁵ rad/ns, the strongest possible turn over the measured windows is small. A second calculation uses 10⁻³ rad/ns. Both are numerical probe strengths.
5. The meter difference divided by the summed counts and 2g estimates the real weak value. In the weak limit, routing a small copy of a stored amplitude to the second pointer component is equivalent to tagging it for detection. For final amplitudes y and propagated tags z the numerator becomes 2g Re⟨y,z⟩ to first order. Summing all exits and using conservation recovers the nonnegative integrated occupation. Restricting to transmission retains interference between tagged and untagged amplitudes. **The two analyzer channels are a simulation of the ideal weak readout.** The experiment measures a separate optical phase on a coherent input and sorts by clicks. The weak, linear, per-photon reduction follows [Thompson et al.](https://arxiv.org/abs/2310.00432) and [Angulo et al.](https://doi.org/10.1103/gjfq-k9dv). We have not simulated the complete electronics or the photon statistics of the source.

In the second implementation a discrete Fourier transform propagates the same cell transfer function. Its adjoint differentiates the transmitted output with respect to the stored amplitude. This derivative is an offline calculation. The independently implemented forward detector has no adjoint. The full-record selected integral also checks against the transmitted intensity centroid shift for these real symmetric input pulses. Only the finite windows enter the measured ratio comparisons.
## Results and limits

The [2026 publication](https://doi.org/10.1103/gjfq-k9dv) quotes the two endpoint ratios. The numerical panel data below come from [preprint Figs. 2 and 3](https://arxiv.org/pdf/2409.03680#page=4). We use the finite-window predictions plotted as hollow squares. Signed errors equal measured minus predicted divided by the plotted standard error.

| Panel | RMS ns | OD | Measured ratio | Forward | Error | Published theory | Error |
|---|---:|---:|---:|---:|---:|---:|---:|
| a | 10 | 2.2 | −0.114 ± 0.308 | +0.139 | −0.82 | +0.139 | −0.82 |
| b | 10 | 4.0 | +0.539 ± 0.279 | +0.453 | +0.31 | +0.449 | +0.32 |
| c | 18 | 2.1 | −0.112 ± 0.307 | −0.168 | +0.18 | −0.165 | +0.17 |
| d | 18 | 3.9 | +0.293 ± 0.147 | +0.236 | +0.39 | +0.220 | +0.50 |
| e | 27 | 1.8 | −1.141 ± 0.222 | −0.687 | −2.05 | −0.680 | −2.08 |
| f | 27 | 4.1 | −0.419 ± 0.278 | −0.100 | −1.15 | −0.112 | −1.10 |
| g | 36 | 3.1 | −0.820 ± 0.306 | −0.838 | +0.06 | −0.829 | +0.03 |

Panel a has the opposite central sign within uncertainty. Both calculations undershoot the negative magnitude in e and f. Panel c has a trace discrepancy even though its integral fits. For e and g the nearest nonnegative prediction lies 5.14 and 2.68 reported statistical errors away. These are pointwise distances with no systematic or selection allowance. There is no combined significance claim.

![Selected phase with error bars and the calculated unselected and selected responses](trace.svg)

The solid line uses the selected response, the dashed line the unselected response. Both share a gain set by the unselected peak. A normalization cancels in the ratio. The pulse centre uses the reported common alignment (about 252 ns). The quoted 25 MHz low-pass filter acts on the measurements. We leave both theory curves unfiltered as in the source comparison. `results.json` keeps the ±8 ns registration stress, the alternative endpoint treatments and all signed trace residuals. The authors’ 30% cutoff uses the predicted absolute selected trace. This makes the windows theory-informed.

### Transfer between two instruments

[Sinclair et al.](https://doi.org/10.1103/PRXQuantum.3.010314) report +0.77 ± 0.16 for a fitted peak. The [earlier analysis](https://arxiv.org/pdf/2010.02200#page=5) fitted a signal template and a cubic background to 36 samples and combined probe detunings after noise checks. At the same nominal 10 ns and OD 4 we obtain +0.637 from that type of fit and +0.453 from the later window integral. The former uses the simulated unselected template, an assumed sampling origin and no noise weighting. Moving the origin by up to half a sample in 1 ns steps spans +0.637 to +0.653. The latter uses the window of b, which has a plotted RMS of 9.911 ns in the full seven-row comparison. Both central residuals are within one quoted standard error. The two preparations differed in probe tuning and noise controls. This is a retrospective compatibility check using one nominal pulse and two readouts. It cannot distinguish between physical interpretations.

### Data audit

- Transcribed axis ticks, error-bar ends and hollow marker offsets from the [arXiv source](https://arxiv.org/src/2409.03680) file `figures/summary_plot.pdf`. Its third figure has upward y. The y coordinates 231.743152 and 106.035543 mean 0 and −1. The x coordinates 97.166979 and 166.227807 mean 10 and 15 ns. Hollow marker translations accumulate separately for the a/c/e and b/d/f series. Panel g has a single square centre.
- Figure 2 of the compiled preprint, exported to SVG with Poppler, has downward y. `data/panels.csv` records each local origin, one labelled y tick and the two window markers. Horizontal scale is 0.80006 drawing units/ns. `errorbars.txt` retains two endpoints per blue mark. `unconditional.txt` records four corners per green square. Connecting paths sometimes skip samples. `reference.txt` retains the x,y vertices of the orange theoretical line per panel. The files are digitizations, with graphical precision only.
- The reported integrated uncertainty includes correlations. The 252 phase samples share those measurements. We lack the full covariance and shot records. Interpolating both traces at the plotted boundaries before integration recovers a–f within 0.005. For g the graphical reconstruction is −0.951 and the published value −0.820. Both remain in the record. They are reductions of the same experiment. The primary score uses Fig. 3. No tuning to remove the difference.
- [Supplement III](https://arxiv.org/pdf/2409.03680#page=12) reports +0.07 ± 0.29 with no atoms at 27 ns and +0.43 ± 0.23 with signal bypass at 36 ns. Probe-only raw values +0.19 ± 0.62 and +0.16 ± 0.50 correspond to estimated contributions of at most +0.02 ± 0.06 and +0.02 ± 0.05 under the stated 10% limit. These are control conditions. No arbitrary subtraction or pooling.
- Numerical checks use 256 regions and 0.25 ns ticks with a 1024 ns guard on each side of the centre. A 512-region, 0.125 ns replay shifts no ratio by 0.004 or more. At fixed resolution, agreement of forward and derivative calculations is within 2 × 10⁻⁷. These are convergence diagnostics, independent of the laboratory systematics.

## Reproduction

From the repository root in an environment with Python 3.12, NumPy and SciPy, run

```sh
python3 -m pip install numpy scipy
python3 -m quantum.energy_exchange.excitation_time.replay
python3 -m unittest quantum.energy_exchange.excitation_time.test_replay
```

The [replay](replay.py) runs the seven physics tests before evaluating the full grid of inputs. It compares all numerical fields with the saved [results](results.json), allowing a relative tolerance of 10⁻⁷ or an absolute tolerance of 5 × 10⁻⁸ for software and platform differences. These are replay tolerances. The scientific comparison uses the statistical errors in the table. The separate record tests check the shared miss and reject corrupted records.

The new files are `build/excitation-time/results.json` and `build/excitation-time/trace.svg`. The table uses the direct pointer for the forward column and the independent response calculation for its signed error. Both give the same displayed ratios. The reference column comes from the paper. For each panel, `trace` includes the measured phase, uncertainty, unselected calibration, both predictions and signed errors. The `peak` object records the earlier protocol. [Audit code](audit.py) · [Digitized input data](data/)

To rebuild the [archived research note](Hajduch-forward-change.pdf), use Typst 0.14.2 with Noto Sans and Noto Serif. From this directory run `typst compile note.typ Hajduch-forward-change.pdf`. The short identifier on the last page records the original research revision. For the public sources cite [this edition](../../../CITATION.cff).

The [opening illustration](rubidium.png) was generated for this project using OpenAI image generation. It is a schematic. The phase diagram and measured trace have separate [vector](phasor.svg) and [numerical](trace.svg) sources. The observations and reference curves are credited to the cited authors and retain their original terms.
