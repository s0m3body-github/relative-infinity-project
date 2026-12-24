# From the swap frequency to energy stored in the cavity

[Illustrated research note](Hajduch_Cavity_Energy.pdf) · [Measured counts and calibrations](data/fig3c_counts.npz) · [Population estimates](results/populations.csv) · [Dependence on reconstruction assumptions](results/sensitivity.csv)

## What the measured cavity state says

The measured swap frequency predicts oscillation timing more accurately than the two-photon yield. We reduced 68,445,000 individual Fig. 3c readouts, covering the vacuum and both preparations by both methods. The independently calibrated square-pulse model predicts a 76.9% probability of ending in the two-photon state. Integrating the actual maps gives 66.5% and 62.8%. Each result is within 0.1 percentage point of its published overlap. The acquisition and tomography calibrations are distinct from the Fig. 3a rate fit, although they come from the same laboratory campaign. [Source paper](https://doi.org/10.1038/s41467-024-50201-7) · [Finite-map integrations](results/overlaps.csv)

| Preparation | Square-pulse target probability | Wigner target overlap | Characteristic target overlap |
| --- | ---: | ---: | ---: |
| One photon | 90.04% | 91.19% ± 2.81 pp | 82.75% ± 0.28 pp |
| Two photons | 76.86% | 66.52% ± 1.92 pp | 62.78% ± 0.31 pp |

Here pp means percentage points. The quoted errors reflect block variability only. Moving F₀ by its block standard error changes the predictions by 0.12 and 0.22 pp. The finite integration grid gives ideal-target self-overlaps greater than 0.9990 for both targets and both methods. An ideal-target grid check cannot bound the unmeasured tail of an arbitrary experimental state. The two-photon residuals of 10.3 and 14.1 pp are descriptive differences. The approximate pulse areas and shared calibrations preclude a significance claim about the exchange law.

| Preparation | Square-pulse mean photons | Wigner estimate at target cutoff | Characteristic estimate at target cutoff |
| --- | ---: | ---: | ---: |
| One photon | 0.900 | 0.918 ± 0.023 | 0.830 ± 0.002 |
| Two photons | 1.669 | 1.690 ± 0.023 | 1.674 ± 0.003 |

The two-photon sequence illustrates why an apparent agreement in mean energy needs a second check. The two fits assign 11.0% and 31.7% to the one-photon level, yet give almost the same mean after enforcing a two-photon ceiling. Extending the fit through level five yields means of 2.365 and 1.899 photons. These shifts quantify how much the inferred energy depends on the reconstruction.

There are direct signs of calibration or reconstruction limitations. The characteristic two-photon map reads 0.863 ± 0.015 at zero displacement, where the ideal value for *every* physical state is 1. For the Wigner two-photon preparation, the sum of the three unconstrained overlaps for levels 0, 1 and 2 is 0.631, smaller than the target overlap of 0.665. Treating every individual finite-map integral as an exact population would assign a negative combined probability to levels zero and one. The calibrated maps reproduce the published features, including central Wigner parities −0.899 and +0.756. They cannot identify the contribution of preparation loss, readout distortion and higher levels individually. The separately acquired characteristic line contrasts for preparations 0, 1 and 2 are 0.990, 0.943 and 0.803. Applying them changes the two-photon low-level mean from 1.674 to 1.725. [Readout and fit checks](results/populations.csv) · [Reconstruction sensitivity](results/sensitivity.csv)

## The prediction fixed before reading the maps

Valadares et al. prepared a transmon excitation, tuned it through a resonant interaction with a storage cavity, and then characterized the cavity. They repeated the excitation and swap to target two photons. Fig. 3a monitors the transmon while the exchange takes place. Fig. 3c reads the destination in separate acquisitions. Both probe local matter–mode dynamics. In Hajduch's language these are successive local energy transformations. The physical interval runs from the preparation pulses to the tomography probe. The control electronics label pulse durations in ns. A co-moving reference of frequency νref would accumulate νref × duration cycles over each interval. [Primary paper, Fig. 3](https://doi.org/10.1038/s41467-024-50201-7)

We use the archived resonant population frequency F₀ = 13.259519 MHz with block standard error 0.020960 MHz from the [earlier detuning comparison](../detuning/README.md). For a resonant square pulse exciting the jth exchange doublet, qⱼ = sin²(π F₀ √j tⱼ). The paper reports about 30 ns for the first swap and 50 ns for both. Our primary calculation takes t₁ = 30 ns and t₂ = 20 ns literally. The idealized initial state is vacuum, each off-resonant qubit excitation pulse implements a full flip X, and the swaps conserve total excitation on resonance. After one pulse the cavity populations are (1−q₁, q₁). For the second preparation the first successful branch enters |e,1⟩ and the residual |e,0⟩ branch flips to |g,0⟩. The final populations are (1−q₁, q₁(1−q₂), q₁q₂). A surviving coherence between |0⟩ and |2⟩ leaves these probabilities and the energy unchanged. Duration, coupling, and the factor √j fix both rows. If the transmon is actively reset and re-excited between swaps, the failed first branch evolves differently and the mean energy changes.

Energy above vacuum for this single approximately harmonic mode is hνc × mean photon number. At the paper’s storage frequency νc = 5.740 GHz, one photon supplies 3.803 × 10⁻²⁴ J (rounded). The calibrated exchange frequency measures how quickly that quantum can move. The two frequencies serve different physical roles. This is energy retained at tomography after the preparation sequence. An integral of energy flow or dissipation throughout the apparatus requires additional records.

The independently measured Fig. 3a phase provides a timing check. Regress the nominally resonant transmon population on a drifting mean and damped cosine and sine, using the previously fixed F₀ and 1.5 μs envelope. For coefficients A and B, the phase-equivalent extra evolution is −atan2(B,A)/(2πF₀) = 6.215 ns. The oscillatory first minimum is then 31.49 ns in programmed duration, consistent with the low measured populations at 28 and 36 ns. Applying this same offset to both swaps predicts target probabilities 0.996 and 0.995. The second doublet’s phase is unmeasured in this calibration. The 16 ns spectroscopy probe and its example flux step in Fig. 2c cannot supply the two missing preparation waveforms. The Fig. 3 HDF5 files contain readout settings and libraries of operations, and the pinned repository supplies plotting programs. These records do not specify separate calibrated resonant pulse areas for the two Fig. 3c preparations. The supplementary discussion also identifies an 80 ns transmon excitation pulse and dephasing as possible preparation limitations. [Timing alternatives](results/pulse_predictions.csv) · [Supplementary Notes 3–4](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41467-024-50201-7/MediaObjects/41467_2024_50201_MOESM1_ESM.pdf)

A common local clock-rate multiplier cancels in F₀/νref, so expressing the prediction in counts as sin²[π√j (F₀/νref) Cⱼ] makes it independent of the time unit. A Hajduch-specific prediction would require an independent law that changes an observable such as this ratio or the exchange probability for the same initial state and incoming drive. Neither local velocity nor gravitational potential was varied in these measurements.

## How to read a finite map

The Wigner readout measures displaced parity. In the dimensionless parity convention, the response of number state n at displacement β is (−1)ⁿ exp(−2|β|²) Lₙ(4|β|²). For the real, symmetrically ordered characteristic function at displacement ξ the response is exp(−|ξ|²/2) Lₙ(|ξ|²). Here Lₙ is the ordinary Laguerre polynomial. The first readout measures an even-minus-odd probability at the origin. Every normalized state gives the second readout exactly one at the origin. A signed parity, a target-state overlap, and a mean energy are three different observables. [Supplementary Note 4](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41467-024-50201-7/MediaObjects/41467_2024_50201_MOESM1_ESM.pdf)

We used the authors' acquisition order, thresholds, Gaussian vacuum calibrations, eight equally weighted Wigner runs, and state-specific imaginary-map mean offsets for the characteristic readout. We use the independently fitted one-dimensional vacuum width σ to convert the raw displacement grid coordinates x,y into β = (x+iy)/(2σ) or ξ = (x+iy)/σ. The authors plot the nominal Wigner axes directly. Their characteristic plotting script computes contrast estimates from another line scan but leaves them out of the displayed signal. Our primary comparison likewise retains that visibility loss. The line-contrast row exposes the effect of applying those separately acquired state-specific gains. We keep the published zero displacement fixed. [Wigner code](https://github.com/Qcrew/Valadares-NC-ODT/blob/1e20cfe7f090b13a0b8571629b83691987da8171/fig3/plot_fig3c_wigner.py) · [Characteristic-function code](https://github.com/Qcrew/Valadares-NC-ODT/blob/1e20cfe7f090b13a0b8571629b83691987da8171/fig3/plot_fig3c_char.py)

For target j we solve equal-pixel least squares on the measured 39 × 39 grid. Fit populations are nonnegative, sum to one and occupy levels 0,…,j. The design averages the per-run number-state responses under the same weights as the data. Averaging a square grid under its four quarter-turns exactly removes possible number coherences with level differences 1, 2 or 3. For the wider diagnostic extending to level 5 we assume a number-diagonal state. Every face of the small probability simplex is checked by linear least squares. The population producing the smallest residual gives the constrained estimate. Physical truncation is explicit. A good fit to the target-state pattern alone cannot establish this truncation.

We also compute a direct overlap with the ideal target on the finite square. In the parity convention it is (4/π) ∫ parity_meas parity_target d²β, and for the characteristic function it is (1/π) ∫ Re(χ_meas) χ_target d²ξ for a number-state target. The ideal-target self-overlap on the very same grid diagnoses aperture and summation effects. We report these sums without imposing positivity or dividing by the self-overlap. These overlapping uses of the same data cannot be counted as independent evidence. [Finite-grid overlaps](results/overlaps.csv)

A structural limitation holds even if the readout calibration is perfect. Take any state ρ compatible with noisy bounded readouts and form (1−ε)ρ + ε|N⟩⟨N|. The change in any parity or real-displacement expectation is at most 2ε, while the change in mean photon number is ε(N−⟨n⟩). Thus arbitrarily close predictions for every finite map pixel may have arbitrarily different mean energies. A hard excitation ceiling, an independently bounded tail moment, or another energy-sensitive record is needed for a finite upper bound. This is separate from numerical precision or the ability to resolve low Fock levels.

## Numerical and acquisition checks

The population fit uses floating-point least squares over a finite set of simplex faces. A synthetic mixture with a known quadrupolar coherence verifies the four-rotation average, signs and inversion on this grid to 10⁻¹². This checks the algorithm on its own inputs. The measurement comparison uses all measured pixels. Subsampling alternate grid rows and columns and repeating the fit inside a disk of raw radius 1.5 test its sensitivity to sampling and aperture. Neither operation creates a higher-resolution measurement.

Wigner standard errors use leave-one-run-out fits across eight calibrated acquisitions (seven runs of 250 repetitions and one of 750 per grid point and channel, preserving the authors’ equal run weights). The characteristic map uses ten consecutive 500-repetition blocks from one 5,000-repetition acquisition. Its block errors are conditional on the shared one-dimensional calibration. Offset removal uses the imaginary map of each state and the mean is recomputed for each block. The characteristic widths and Wigner gains may carry shared systematics that do not decrease with these block counts. The published overlaps have no quoted per-state standard errors in the supplement. All residuals in populations.csv are RMS in the dimensionless *readout*, after quarter-turn averaging. They are not energies or likelihood ratios.

## Reproduction

From the project root, with Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2, run the following. The first line uses the included reduced counts plus the earlier [frequency fits](../detuning/results/chevron_transfer.csv) and [resonant-sweep counts](../detuning/data/swap_counts.csv). Typst rebuilds the PDF using the figure in the study results directory.

```sh
python3 -m quantum.energy_exchange.tomography.analyse
python3 -m quantum.energy_exchange.tomography.figure
python3 -m quantum.energy_exchange.tomography.check
typst compile quantum/energy_exchange/tomography/paper.typ quantum/energy_exchange/tomography/Hajduch_Cavity_Energy.pdf
```

For a fresh extraction, the following commands also require network access, Python 3.11+ on Linux for the download helper, h5py and about 1.3 GB of disk. Each object is checked against its SHA-256 in the Git LFS pointer at the pinned revision before extraction. [Authors’ data directory](https://github.com/Qcrew/Valadares-NC-ODT/tree/1e20cfe7f090b13a0b8571629b83691987da8171/fig3/data)

```sh
python3 -m quantum.energy_exchange.tomography.fetch build/exchange-tomography/raw
python3 -m quantum.energy_exchange.tomography.extract build/exchange-tomography/raw
```

In the compressed NumPy file, w_count and c_count store integer counts with axes (run or block, y, x, preparation 0/1/2, channel A/B). Grid indices 0…38 correspond to −1.9…+1.9 in steps of 0.1 along each axis. Wigner A/B are the two parity-analysis rotations. Characteristic A/B are the real and imaginary readouts. w_reps and c_reps supply all denominators. w_x, w_cal, c_cal and c_contrast store the original one-dimensional calibration abscissae or averaged calibration signals used by the published plotting procedures. File prefixes in extract.py identify the acquisitions without relying on chronological filename sorting.
