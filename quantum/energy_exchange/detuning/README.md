# Two published tests of local energy exchange

The [earlier coherent-state comparison](../coherent/README.md) found different one-photon peaks in two preparations in 2008. Two later experiments supply the pulse controls and readouts needed to go further using existing records. We located a calibrated photon-number series in the 2009 Hofheinz supplement and a separate pulse-response record, shot-level detuning sweep, and cavity tomography in the Valadares 2024 archive. The search of the 2008 publication, the group's public papers and the linked later material did not locate a pulse-resolved detuning record identified as the original 2008 run. These comparisons test the law in other runs. [Illustrated report](Hajduch_Published_Swap_Tests.pdf) · [Code and reduced data](Published_Swap_Tests.zip)

## Local prediction

The resonant coupling between |g,n⟩ and |e,n−1⟩ scales as √n in this two-state sector. Write F₀ for the resonant one-photon population frequency in cycles per second and δ for the qubit–mode mismatch in Hz. For one excitation the ideal square-pulse law gives

    F(δ)² = F₀² + δ²,
    P_swap(t) = (F₀/F(δ))² sin²(π F(δ) t).

For n photons on resonance the first maximum occurs at τₙ = 1/(2 F₀√n). A frequency mismatch therefore makes the population cycle faster while reducing its maximum transferable fraction. At nonzero δ an ideal constant pulse starting in a bare state never achieves a complete swap. This distinction matters to a computational term defined by energy transformations. One can replace local duration t by C/νref, where C counts cycles of a co-moving calibrated oscillator between the pulse edges. The actual records use local control electronics for duration. Neither experiment varies a relativistic speed or gravitational potential. The √n matrix element and conversion to proper phase remain assumptions shared with ordinary quantum mechanics. [Underlying exchange derivation](../coherent/README.md)

## A measured duration for each of fifteen photon numbers

Hofheinz et al. swept flux-pulse amplitude and duration to locate resonance, adjusted pulse edges to improve transfer, then measured optimal durations using a common overshoot setting. The plotted points encode durations that maximize population transfer. We extracted the centers of all 15 data markers in supplementary Fig. S2 using the labeled ticks, excluding the fitted line. The one-photon duration of 24.0528 ns sets the entire scale. For n = 2…15, τ₁/√n predicts the other 14 settings with RMS error 0.286 ns and largest absolute difference 0.801 ns at n = 2. At 15 photons the prediction is 6.210 ns and the plotted value 6.006 ns. The supplement gives no individual duration uncertainties. The decimal places in the CSV preserve figure extraction. [Original paper](https://doi.org/10.1038/nature08005) · [Supplement §§4.3–4.5 and Fig. S2](https://web.physics.ucsb.edu/~martinisgroup/papers/Hofheinz2009supp.pdf) · [Extracted durations and predictions](results/photon_transfer.csv)

The paper reports a coupling near 19 MHz in its population-frequency convention. An instantaneous ideal switch with this value would give 26.3 ns for a first transfer. Our calibration uses the measured programmed duration and therefore absorbs part of the finite-edge response. The supplement documents a 2.3 ns rise and pulse overshoot. Higher-number preparations build upon earlier pulses. This tests the scaling of the observed optima and does not measure state purity or a universal microscopic timescale.

## A complete detuning sweep with a measured pulse response

Valadares et al. released the individual in-phase readouts and their classification threshold. We used the same first 2,000 repetitions as the paper's plotting code for each of 73 pulse settings at 50 durations, 4 to 396 ns. This makes 7.30 million classifications. The [reduced counts](data/swap_counts.csv) keep ten consecutive acquisition blocks of 200 per point. The independent π-pulse spectroscopy in Fig. 2c measures the response of the transmon frequency to an example flux step. With pre-step and plateau medians fixed on samples 0–39 and 200–999, the archived interpolated cut changes by about 105.4 MHz and crosses 10–90% in 11.7 ns. The probe lasts 16 ns; 11.7 is a graphical/interpolated estimate within the instrument response. The paper reports a rise shorter than 16 ns. This example pulse does not give a separately measured waveform for every Fig. 3a setting. [Primary paper](https://doi.org/10.1038/s41467-024-50201-7) · [Authors’ data and plotting scripts, pinned revision](https://github.com/Qcrew/Valadares-NC-ODT/tree/1e20cfe7f090b13a0b8571629b83691987da8171) · [Frequency response cut](data/scope_cut.csv)

At each setting we estimated the oscillation frequency directly from the classified probabilities. The fit has a linear background and a damped sine and cosine with free phase, using the authors' approximate 1.5 µs envelope time. Frequency is searched over 5–45 MHz. The fitted zero-duration peak-to-peak modulation is our contrast. Only the nominally resonant trace calibrates the prediction for the other settings. We obtain F₀ = 13.260 MHz and contrast C₀ = 0.651. The corresponding block jackknife standard errors are 0.021 MHz and 0.014. The paper’s quoted g/(2π) = 6.65 MHz was itself obtained from vacuum oscillations in the later thermal cycle. The separately measured avoided crossing of 14.6 MHz belongs to an earlier thermal cycle. Treating 13.3 MHz as an independent prediction would double count the swap data. [Supplement, Notes 1 and 4 and Fig. S9](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41467-024-50201-7/MediaObjects/41467_2024_50201_MOESM1_ESM.pdf)

The raw horizontal coordinate is a pulse setting. The authors' Fig. 3a script places ticks at 0.40, 0.47 and 0.55 and the published figure labels them −20, 0 and +20 MHz. We interpolate linearly on each side, using all 60 other archived settings between those bounds. No free detuning, coupling, visibility or asymmetry is fitted to those 60 settings in the predictions. A straight line through just the two outer ticks changes the frequency RMS from 0.93 to 1.14 MHz. The readout fits estimate each observed frequency and contrast from its own trace. Their uncertainties are distinct from uncertainty in the pulse-to-frequency calibration. [All comparisons](results/chevron_transfer.csv) · [Authors’ Fig. 3a script](https://github.com/Qcrew/Valadares-NC-ODT/blob/1e20cfe7f090b13a0b8571629b83691987da8171/fig3/plot_fig3a.py)

| Nominal δ (MHz) | Measured F (MHz) | Predicted F (MHz) | Measured contrast | Predicted contrast |
| ---: | ---: | ---: | ---: | ---: |
| −20 | 23.26 | 24.00 | 0.114 | 0.199 |
| 0 (calibration) | 13.26 | 13.26 | 0.651 | 0.651 |
| +20 | 26.15 | 24.00 | 0.215 | 0.199 |

The RMS errors across the 60 settings are 0.93 MHz and 0.058 in contrast. Keeping both observables constant at their central values gives 5.86 MHz and 0.310. Repeating the computation using the first and second groups of 1,000 repetitions yields frequency errors of 0.91 and 0.95 MHz. A second diagnostic predicts contrast from the measured frequency in each trace, eliminating the nominal horizontal coordinate. It still gives a contrast RMS error of 0.077. The two estimates from each trace are statistically related. Assigning the residual solely to axis calibration is insufficient in the fixed-contrast model. Finite edges, preparation, readout and the response model are still relevant. Ten-block jackknife errors in the tabled CSV describe counting and acquisition variability; they exclude shared calibration and model uncertainties.

The same publication also measured the *destination* of the energy using cavity tomography. Its authors report Wigner-derived overlaps with the target one- and two-photon states of 91.1% and 66.6%; the corresponding characteristic-function estimates were 82.8% and 62.8%. These are published estimates, not new fits here. They address a different question from a qubit population oscillation: how well the cavity ended in the intended state. The two overlap methods are not repeated independent trials of the exchange rate. The archive contains the underlying Fig. 3c files. [Supplement, fidelity estimation](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41467-024-50201-7/MediaObjects/41467_2024_50201_MOESM1_ESM.pdf) · [Tomography archive](https://github.com/Qcrew/Valadares-NC-ODT/tree/1e20cfe7f090b13a0b8571629b83691987da8171/fig3/data)

## Decision and reproduction

Keep the two-state exchange law as the baseline for predicting rates, and keep an independent readout of how much energy reached the destination. These published measurements let the project check both. They do not determine the 2008 pulse calibration, a gravity-dependent local ratio or a correction specific to Hajduch. The residuals identify examples in which modeling the pulse and the readout matters. The [post-pulse energy comparison](../tomography/README.md) uses the Fig. 3c cavity tomography in the same Valadares release.

Python 3.12, NumPy 2.5.5 and SciPy 1.18.1 suffice for the two tables. Matplotlib 3.11.2 generates the figure. To re-extract, use h5py 3.16.0 and Poppler's pdftocairo. The release includes reduced measured data and the script checks SHA-256 hashes before repeating extraction. The harmonic regression and fits use floating arithmetic; no rigorous bound on experimental residuals is claimed. Use the project or extracted bundle root.

```sh
OPENBLAS_NUM_THREADS=1 python3 -m quantum.energy_exchange.detuning.analyse --out build/detuning-results
python3 -m quantum.energy_exchange.detuning.figure --out build/detuning-results
```

For the source records, save the [2009 supplementary PDF](https://web.physics.ucsb.edu/~martinisgroup/papers/Hofheinz2009supp.pdf) as `2009supp.pdf`, the [large-file HDF5 object](https://media.githubusercontent.com/media/Qcrew/Valadares-NC-ODT/1e20cfe7f090b13a0b8571629b83691987da8171/fig3/data/104524_somerset_vacuum_rabi.h5) as `rabi.h5`, and the [frequency response cut](https://raw.githubusercontent.com/Qcrew/Valadares-NC-ODT/1e20cfe7f090b13a0b8571629b83691987da8171/fig2/data/pi_scope_1d_cut.npz) as `scope.npz` under `build/exchange-detuning/`. The HDF5 object is 177,581,216 bytes. Then run

```sh
python3 -m quantum.energy_exchange.detuning.extract build/exchange-detuning --out build/detuning-data
OPENBLAS_NUM_THREADS=1 python3 -m quantum.energy_exchange.detuning.analyse --data build/detuning-data --out build/detuning-results
```
