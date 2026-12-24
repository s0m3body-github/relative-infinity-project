# Forward physical change and signed observations

Research shortlist, 18 December 2026. The [first numerical results](transfer/README.md) cover the microwave, neutron and molecular records. The fibre ring still needs data. Each experiment tests a different observable. Use the same physical parameters for all readouts of a fixed apparatus and setting. Permit changes to independently measured controls. Keep the conventional calculation on the same records. The similar signs do not make group delays, weak excitation readings and relative emission phases interchangeable.

## 1. Predict reflected microwave pulses from spectroscopy

[Cheng et al., Physical Review Letters (2025)](https://doi.org/10.1103/fkzb-fxv4) varied the coupling to a mirror and the strength of a control tone in two superconducting devices. The [four time-domain readings](cheng-delay-candidates.csv) come from [preprint Figs. 2f and 3f](https://arxiv.org/pdf/2409.07731v1#page=3). The quoted widths are the printed ± values. Verify their statistical convention before using them in a joint score.

| Device and setting | Shift relative to its far-detuned reference |
|---|---:|
| 1 at 7.799 GHz | +18 ± 1 ns |
| 1 at 7.6057 GHz | −14 ± 4 ns |
| 2 at −152.1 dBm | +269 ± 1 ns |
| 2 at −138.1 dBm | −72 ± 49 ns |

Use the complex reflection spectra to constrain exchange, loss and detuning for each device. Freeze those parameters before processing the time traces. Predict the reflected waveform from the supplied input pulse using a causal local exchange. Compare the same waveform with the paper’s optical Bloch calculation. Apply the reported pulse fitting protocol and keep the far-detuned reference pairs. The phase derivative and its source spectrum are dependent. Treat the observed pulse shapes as the second readout. The delay of a fitted peak is distinct from the first detectable signal.

Preserve the near-zero-reflection region, the high-power delay suppression at −115.1 dBm and the split output for a 105 ns pulse in supplement Fig. S4. Do not count the 269 ns setting twice. The sign of the −72 ± 49 ns point alone is weak evidence. [Source archive](https://arxiv.org/src/2409.07731v1) includes the original main and supplementary figure PDFs. No raw shot archive verified.

## 2. Compare the circulating pulse and the output of a fibre ring

[Nakamura et al., Optics Communications (2025)](https://doi.org/10.1016/j.optcom.2024.131209) measured the pulse inside a ring and the total output under different selection settings. Calibrate propagation and round-trip attenuation on the circulating field. Combine it coherently with the direct field and predict mean output arrival times across settings. Keep the splitter’s effect on circulation when changing its setting. The authors offer data on reasonable request. No request has been sent.

## 3. Check both exit counts in neutron interferometry

[Masiello et al., npj Quantum Information (2026)](https://doi.org/10.1038/s41534-026-01376-y) measured intensities in both output ports and inferred complex path weak values. Retain the balanced and unbalanced runs, blocked-arm measurements, incoherent background, phase calibration and the alternative extraction in the [preprint appendix](https://arxiv.org/pdf/2606.24798). Predict both port counts before deriving any weak values. A negative inferred path weight can coexist with nonnegative counts. Derived weights reuse the counts. The [ILL dataset](https://doi.org/10.5291/ILL-DATA.CRG-3125) lists a public release with login required for download. Figures are public.

## 4. Reverse molecular handedness and check the delay

[Han et al., Nature (2025)](https://doi.org/10.1038/s41586-025-09455-4) report forward–backward photoemission delays of about 60 attoseconds at sideband 8, with opposite signs in the two mirror forms of methyloxirane. This tests a relative timing difference. Use mirrored molecular geometry, a shared excitation law and the measured angular acceptance. Fit the oscillatory phase traces with the same reference convention in both hemispheres. Reserve the opposite handedness and other energy bands for transfer. Include the infrared step in the ionization model. The [ETH archive](https://doi.org/10.3929/ethz-b-000741781) contains MATLAB figures for angle and energy resolved spectra, delay curves and polarization comparisons. These are figure data, without verified event-level records.

## Prospective test of the existing rubidium simulation

[Thompson et al., APS DAMOP, June 2026](https://meetings-archive.aps.org/damop/2026/e07/1/) describe work toward selecting photons scattered to the side. The abstract gives no measured result. The existing model predicts **+25.55 ns** for all side exits in the original 36 ns pulse window. A detector collecting one solid angle may yield a different number. Before comparison, freeze the collection modes, recoil and scattering assumptions, detector acceptance, pulse and integration window. Test the selection-weighted sum of transmitted and scattered weak readings against the unselected reading only for an exhaustive set of outcomes. Propagate common calibration errors.

## Local acquisition record

Public source files were retrieved under `build/weak-candidates/`. The Cheng paper and archive are `2409.07731.pdf` and `cheng-src.tar`. The Masiello preprint is `2606.24798.pdf`. The Han archive is `ETH_data_chiral_RABBIT.zip`, including `Figure3/Fig.3f.fig` and `Figure4/Fig4c_compare_delay.fig`. Reacquire from the source links if the build cache is absent. Use the shared scheduler for analysis.
