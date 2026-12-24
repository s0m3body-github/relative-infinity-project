# Does microwave heating predict the spin frequency?

On 120 warmer measurements, the cold absorbed-energy calibration and independent spin thermometer give **203.6 kHz RMS error**. Predicting zero shift gives **118.2 kHz**. On spin Q1 at 150 mK, the strongest prepulse gives a shift of **−109 kHz** and the calibrated heat law predicts **+241 kHz**. A separate 50 mK cooling series does show a delay-dependent resonance. A single relaxing mode predicts ten interleaved delays with **20.4 kHz** RMS error. A fitted constant gives **40.1 kHz** and a straight line in delay gives **17.1 kHz**. [Published experiment](https://doi.org/10.1103/PhysRevX.13.041015) · [Undseth and colleagues' source data and notebooks, version 2](https://zenodo.org/records/8233351) · [Signed live comparisons](records.py)

![Two spins at three withheld bath temperatures and the separately measured cooling series](temperature.png)

In the two prepulse panels, points show fitted resonance shifts with conditional uncertainties and lines show the cold-calibrated prediction. The recovery panel uses a separate run.

## Measurements and calibrations

Undseth et al. measured silicon spin resonances on device SQ21-1-2-10-DEV-1. The bath thermometer comes from Fig. 2, the microwave prepulse spectra from Fig. 6 and the delay series from Fig. 5. We recovered **11,235 probability bins** with their numbers of selected shots in the prepulse and recovery series, fitted 231 resonance lines and reconstructed 26 bath calibration frequencies. Two bins lack usable selected-shot data. Each resonance fit uses the driven two-level line shape, a free centre, Rabi width, rotation angle, visibility and offset. The binomial uncertainties use the number of selected shots; excess line-shape scatter inflates the centre error. The median conditional centre error is 13.8 kHz. The nominal number of acquired shots per bin was 2,000. [Archived centers](data/centers.csv) · [Frequency bins, probabilities and selected counts](data/spectra.csv.gz) · [HDF5 reduction](extract.py)

The Fig. 2 thermometer uses the authors' coarse spectroscopy references and Ramsey fringe convention at 13–600 mK. The frequency is the coarse centre minus the fringe frequency plus the programmed 2 MHz detuning. Repeated coarse references introduce covariance. Six upper-temperature Q2 settings share the manually specified 16.264545 GHz reference in the authors' notebook. Its independent error is unavailable. The bath, prepulse and delay measurements took place in different runs. Transfer assumes that the within-spin frequency response to temperature survives the changes of operating point. Each prepulse scan supplies its own zero-power offset. [Thermometer, reference identifiers and fit errors](data/bath.csv) · [Authors' Fig. 2 and Fig. 6 notebooks](https://zenodo.org/records/8233351)

## Prediction at a different bath temperature

Let F(T) be the piecewise-linear interpolation of the measured Ramsey thermometer for one spin. The hypothesis gives the equilibrated local degrees of freedom heat capacity proportional to T and a fixed coupling between input energy and absorbed heat. Integrating the heat capacity gives T′² = T² + gE. The predicted shift is F(T′) − F(T). The input E is the squared drive amplitude times its 2 µs duration, expressed in units of the authors' reference 318.6 mV, 248 ns π pulse. It is an electrical exposure calibration. The fitted gain includes thermalization and drive-line transfer. Each spin's 50 mK scan alone sets its gain. The authors swept the magnetic field between the 20 mK measurements and the warmer series. The 20 mK scans serve as an additional diagnostic. [Thermal map and calibration](model.py)

All twenty nonzero amplitudes at each of 100, 150 and 200 mK enter the transfer score on each spin. Spectroscopy supplies the observed signed shifts. The smooth energy-exchange calculation and ordinary heat balance use the same conditional heat capacity, absorption rule and resonance readout here. The criterion requires better RMS than a zero-shift forecast on both spins.

| Spin | RMS at the three withheld temperatures | Zero-shift RMS | Strongest pulse at 100 mK, observed / predicted | At 150 mK | At 200 mK |
| --- | ---: | ---: | ---: | ---: | ---: |
| Q1 | 184.3 kHz | 141.3 kHz | +334 / +804 kHz | −109 / +241 kHz | −16 / +13 kHz |
| Q2 | 221.1 kHz | 89.4 kHz | +82 / +750 kHz | +244 / +224 kHz | −86 / +67 kHz |

The fitted quadratic gains are 962 and 1,294 mK² per equivalent π pulse for Q1 and Q2. A heat capacity proportional to T³ gives 130.7 kHz pooled RMS. Allowing an independent absorbed-energy calibration at **each** amplitude on the connected heating branch at 50 mK still gives 223.7 kHz on transfer under the quadratic law. The measured cold curves therefore contain information that does not transfer by a single change of equilibrium temperature under these assumptions. The negative shifts, apparatus changes and spin dependence limit the attribution to any one microscopic mechanism. The authors leave the highest 150 mK Q2 amplitude off an auxiliary Q2 plot. Keeping its archived spectrum gives the primary score. Omitting it gives 204.4 kHz pooled RMS. Refitting the spectra and coarse bath references with Gaussian lines gives 200.7 kHz against 117.1 kHz for zero shift and preserves the high-power Q1 sign discrepancy. [Source spectra and author notebooks](https://zenodo.org/records/8233351) · [Curve comparisons](records.py)

All shifts sharing a measured zero-power point share its variance. For one scan the conditional covariance is diag(σᵢ²) + σ₀² 11ᵀ. A separate 512-draw calculation propagates the shared rough spectroscopy reference, Ramsey fits, cold calibration and each scan zero jointly. The central 95% ranges of the excess RMS over a zero shift are +15 to +80 kHz on Q1 and +78 to +177 kHz on Q2. These ranges condition on the reported temperatures and the local spectral model. Device drift, absolute chip temperature and the manually supplied reference error remain outside them. [Uncertainty calculation](uncertainty.py) · [Sensitivity results](data/sensitivity.json)

## Return to equilibrium

The 50 mK recovery measurement uses a pulse of approximately three equivalent π-pulse energies and a 5 ms wait between shots. The source HDF5 title and plotted readout identify Q1. The article's discussion names Q2. The authors' notebook also flags a possibly miscopied Ramsey reference and uses a day-of value for its figure. We fit within-run frequency changes and allow a free intercept. Frequencies are displayed relative to exactly 15.978 GHz. [Authors' methods and Fig. 5](https://arxiv.org/abs/2304.12984) · [Labeled original data](https://zenodo.org/records/8233351)

With one local relaxing mode, f(t) = f∞ + A exp(−t/τ). Calibrate all three quantities on alternating delays starting at zero, and score the other ten between 0 and 4 ms. This gives A = +223 kHz and τ = 3.34 ms. Calibrating only on the first 2 ms gives τ = 0.231 ms and misses the ten later shifts by 67.3 kHz. In the conditional resampling the central 95% range of τ spans approximately 1.7–31.5 ms. The changing resonance is measured. Its shape and time constant depend on the calibration window, and a simple trend fits these interleaved data at least as well. [Cooling and time-extrapolation checks](records.py)

## A signed phase test at matched microwave exposure

A spectator spin prepared for Ramsey readout could distinguish a proposed dependence on the driven spin's physical path. Apply exactly the same resonant X pulse to four preparations of the driven spin, +x, −x, +z and −z. Compare the spectator's two Ramsey quadratures after pooling the ±x shots with equal weights and pooling the ±z shots likewise. Match pulse delivery, preparation heating and timing, initialize the same spectator, and measure both quadratures with a common phase reference. Pooling complex coherence before taking its phase preserves the linear measurement probabilities.

The two balanced input density operators both equal I/2. For the same joint initial state of the spectator and environment, with the driven spin initially uncorrelated with them, any common linear quantum evolution gives **zero difference** in the pooled spectator quadratures. This includes ordinary coherent crosstalk and common microwave heating. The preparation-independent Hajduch exchange law shares that prediction. Preparations leaving different charge, heat or controller memory change the physical input and can create a signal.

For a concrete alternative, suppose the spectator accrues an additional phase κ times the driven spin's Bloch-sphere path angle. Under H = ℏΩX/2, each ±x state is stationary while either ±z state traverses the full programmed angle |Θ|. The proposed difference is κ|Θ| modulo 2π, with Θ the pulse area. An independent half-turn measurement could fix a signed κ and a second pulse area could test it. This alternative depends on individual preparations beyond their common density operator. The current Hajduch law supplies no independent nonzero κ. In the published data examined, Undseth measured resonance shifts and Wu measured signed spectator phases while changing drive frequency or amplitude. Neither series supplies the four matched preparation quadratures. The null and the conditional alternative remain mathematical checks. [Exact finite preparations](witness.py) · [Wu experiment](https://doi.org/10.1038/s41567-026-03466-2) · [Wu deposited measurements](https://doi.org/10.5281/zenodo.21507661) · [Related simultaneous-drive experiment](https://arxiv.org/abs/2205.04905)

The [six-spin exposure forecast](../exposure/README.md) uses the separate Fig. 3 duration sweeps to test how the 20 mK response transfers between pulse protocols.

## Reproduction

The live cases use the bundled tables and the Python standard library. Regenerating the centres uses the packages in requirements.txt, the Fig. 2 notebook, and the HDF5 datasets in the FIG2, FIG5 and FIG6 folders of the authors' v2 Raw Data.zip. Put the notebook and the extracted HDF5 files in one directory and pass that directory to the extractor. The original source files are CC BY 4.0, credited to Brennan Undseth and coauthors. [Original files and license](https://zenodo.org/records/8233351)

```sh
python3 -S -m simulator check --case spin-thermal-transfer --table
python3 -S -m simulator check --case spin-pulse-recovery --table
python3 -m quantum.energy_exchange.simultaneous_drives.temperature.extract --source build/spin-temperature --out build/spin-temperature/reproduced
python3 -m quantum.energy_exchange.simultaneous_drives.temperature.extract --source build/spin-temperature --out build/spin-temperature/gaussian --line gaussian
python3 -m quantum.energy_exchange.simultaneous_drives.temperature.uncertainty --out build/spin-temperature/reproduced/sensitivity.json
python3 -m quantum.energy_exchange.simultaneous_drives.temperature.figure --out build/spin-temperature/reproduced/temperature.png
```
