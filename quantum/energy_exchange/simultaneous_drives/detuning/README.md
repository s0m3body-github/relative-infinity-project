# Does a driven spin know which side of resonance the tone is on?

At all three withheld microwave amplitudes, the mean **reversal-sensitive phase** was positive for both Q3 and Q4. Reversing the detuning at fixed drive power isolates this response. The leading virtual-exchange calculation and the ordinary ac Stark law give **5.41 mrad RMS error** over 42 matched frequency pairs. A shift that depends only on drive power gives zero odd phase and misses by **19.25 mrad RMS**. The spin-dependent phase left after averaging the two sides gives a different result. At the strongest held-out Q4 setting it is **−6.39 mrad**. Transferring Q3’s response to Q4 predicts **+1.88 mrad**. [Published experiment, Extended Data Figs. 6–7](https://doi.org/10.1038/s41567-026-03466-2) · [Measurements and cross-spin forecast](detuning.png)

Undseth and colleagues’ independent temperature scans now test a quantitative heating law on a second device. The study also gives a signed spectator-phase test under the same microwave waveform. [Spin thermometry and matched preparations](../temperature/README.md)

## From a local exchange to the measured phase

In the chip frame, the programmed preparation and readout pulses define the events. Write the signed microwave detuning as Δ = f − f₀. A two-state rotating-frame exchange block with diagonal entries 0 and −Δ and off-diagonal coupling g has a bare-connected eigenvalue λ satisfying λ(Δ+λ)=g². Off resonance its shift is odd in Δ. Its leading term is g²/Δ, with absolute error bounded by g⁴/|Δ|³ from the same quadratic equation. Integrating the relative energy shift through the pulse gives the phase. This use of the Hajduch phase law assumes a coherent off-resonant coupling proportional to delivered voltage and the published readout polarity. The fitted gain includes the drive-line transfer, pulse integral and phase conversion. Only the product involving g² and the effective duration is identifiable. The conventional reference uses the leading dispersive shift with the same gain. [Virtual shift and paired forecasts](phase.py) · [Local phase composition](../../../../foundations/local_dynamics/budget_composition/README.md)

The publisher’s workbook contains 456 Q3 phases at six amplitudes and 555 Q4 phases at seven. On each spin, odd-numbered amplitudes calibrate the model and even-numbered amplitudes are withheld in full, including the largest Q3 scan. For each training set, the nearest crossing is bracketed by the extrema of the lowest-power scan. A common resonance is then found by fitting the inner 80 MHz on either side, with a separate offset and dispersive strength per training scan. The resulting centers are 16.451563 GHz and 16.624641 GHz. The fitted parameters printed in Extended Data Fig. 6e reuse the measured scans. We infer fresh centers from the training sweeps. [Source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41567-026-03466-2/MediaObjects/41567_2026_3466_MOESM3_ESM.xlsx) · [All original frequency and phase fields](data/phase.csv)

At offsets of 60, 75, 90, 105, 120, 135 and 150 MHz, interpolate each side on its own observed grid. The positive-side phase minus the negative-side phase, divided by two, is the **odd** component. Their half-sum is the **even** component. The model goes through exactly the same interpolation, including the small even contribution from unmatched frequency grids. The training odd phases set a single gain per spin in A²/Δ. The training even phases set a spin-specific offset and slope in A². The scored case requires the predicted sign for each sweep mean and a smaller odd RMS error than a power-only phase on each of the six sweeps. This is a retrospective, predictive accuracy criterion. The separate Zenodo HDF5 release reproduces all 1,011 phases. Its frequency-sweep groups contain amplitude, frequency and phase. The uncertainties in the adjacent fit-parameter file refer to parameters inferred from these same sweeps. Pointwise errors and cross-frequency covariance remain unavailable. The seven detunings share calibration and sometimes interpolation points.

| Spin | Held-out amplitude | Measured odd | Predicted odd | Measured even | Predicted even |
|---|---:|---:|---:|---:|---:|
| Q3 | 0.0653 | +4.95 | +4.52 | +4.52 | +4.67 |
| Q3 | 0.1305 | +20.67 | +18.06 | +12.71 | +11.76 |
| Q3 | 0.1958 | +39.54 | +40.64 | +22.04 | +23.59 |
| Q4 | 0.0620 | +0.75 | +0.84 | −2.28 | −2.28 |
| Q4 | 0.1239 | +3.85 | +3.34 | −2.09 | −3.63 |
| Q4 | 0.1859 | +7.41 | +7.52 | −6.39 | −5.89 |

Entries are sweep means in mrad. Of the individual odd components, 40 of 42 have the predicted sign. The two exceptions occur at the weakest withheld Q4 drive. The highest Q3 setting misses the measured odd phase by −18.4 mrad at 150 MHz even though its sweep mean is close. An offset-free drive-power model has identically zero odd signal at every matched pair. The even component alone also leaves appreciable frequency structure, especially on Q3. The figure shows the two actual phase levels behind the strongest-drive comparison. [Signed errors at every frequency pair](records.py) · [Figure](detuning.png)

## Can an extra computational phase transfer to another spin?

One conditional hypothesis assigns the same additional signed phase to each unit of positive locally delivered drive strength. To make that statement testable, measure strength by each spin’s calibrated **odd phase at 100 MHz**. The ratio of the even power slope to this odd power slope is **+0.547 on Q3 and −0.565 on Q4**. Moving the fitted center by ±1 MHz and repeating the training gives +0.533 to +0.561 on Q3 and −0.582 to −0.555 on Q4. Those ranges describe a sensitivity check.

For a cross-spin prediction fix the ratio on Q3, use only Q4’s training odd response for its power scale, and set a static Q4 phase offset on its lowest-amplitude sweep. At the three held-out amplitudes the even-phase RMS error is **4.99 mrad**. With the same low-amplitude anchor, keeping a constant phase gives **2.74 mrad**, and learning the even slope on Q4’s training amplitudes gives **1.31 mrad**. A common coefficient with this physical normalization fails as a transferable description of these two spins. A change in the phase per unit of computation remains entangled with the device-specific drive response. Neither a computation count nor its gravitational field was measured. [Transfer and alternate hypotheses](records.py) · [Earlier simultaneous-drive measurement](../README.md)

## What the independent heating control establishes

Extended Data Fig. 7 contains 200 probabilities, comprising 40 frequencies at each of five preheat times. Q4 is driven at a nominal 3 MHz Rabi frequency and Q3 is probed after the heating pulse. In the published figure the Q3 line moves toward higher frequency. Taking the workbook column headings literally reverses that movement. Comparing the five rows against the actual colour map yields a luminance-rank correlation of **0.995** for the listed probabilities read left-to-right, and **0.360** when they are ordered by the workbook’s frequency headings. The audit uses 198 usable bin patches and excludes overprinted green pixels. [Publisher’s figure and caption](https://www.nature.com/articles/s41567-026-03466-2/figures/12) · [Original headings and probabilities](data/preheat.csv)

Fitting a line independently at each time gives a 0-to-120 µs shift of **+0.259 MHz** for a Lorentzian and **+0.266 MHz** for a Gaussian in the figure’s axis order. The workbook labels give the corresponding negative values. The caption of Extended Data Fig. 6a also describes the heating contribution as approximately −0.2 MHz. The original Zenodo HDF5 also has descending frequencies and exactly the same 200 probabilities in the same order. The deposited plotting notebook preserves those frequency–probability pairs. The data deposit and printed figure therefore support opposite directions for the frequency shift. Wu et al. describe a shift magnitude of about 0.22 MHz. Their illustrative curve uses a 200 kHz amplitude and a 60 µs time constant. The preheat experiment shows that ordinary microwave heating measurably moves Q3. Its idle-spin timing, resonance and duty cycle differ from the detuning-phase protocol, and there is no corresponding Q4 map here. Subtracting these frequency shifts from the measured phase would require a calibrated exposure and readout transfer. [Spectrum fits and image audit](heating.py) · [Authors’ HDF5 arrays and plotting notebook](https://doi.org/10.5281/zenodo.21507661)

## Reproduction

The live case and extractor use Python’s standard library. The line fits and figure use NumPy, SciPy, Pillow and Matplotlib. The image audit expects the native-resolution publisher JPEG. With h5py installed, adding `--hdf5 build/wu-detuning` to the extractor checks every phase and heating point against `fig_S6d.h5` and `fig_S7.h5` from the authors’ deposit.

```sh
python3 -S -m quantum.energy_exchange.simultaneous_drives.detuning.extract build/published-local-evidence/wu-source-S.xlsx build/wu-detuning/extracted
python3 -S -m simulator check --case spin-detuning-reversal --json
python3 -m quantum.energy_exchange.simultaneous_drives.detuning.heating --figure build/wu-detuning/preheat-figure.jpg
python3 -m quantum.energy_exchange.simultaneous_drives.detuning.figure
```

[Publisher JPEG for the optional axis audit](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41567-026-03466-2/MediaObjects/41567_2026_3466_Fig12_ESM.jpg)
