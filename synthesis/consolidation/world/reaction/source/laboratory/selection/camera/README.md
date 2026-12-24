# Can missed atoms explain the Stanford detector readings?

23 December 2026 · [Earlier selection and tungsten phases](../README.md) · [Measurements and controls](protocol.md) · [Source extraction](extraction.md) · [Scheduled runs](runs.md)

**The model already delivers too many atoms along the intended paths.** Adding light from missed transfers or scattered atoms reduces the predicted contrast, but the measured contrast falls much further. The strongest count discrepancy occurs at 90 photon recoils. It survives a wide choice of incident velocities under the published count normalization. Giving the normalization its own independent uncertainty weakens that conclusion.

This test uses the [2015 experiment](https://doi.org/10.1038/nature16155) and the [Stanford dissertation, chapter 3](https://purl.stanford.edu/sr449qv1699). A pair of atomic waves splits, exchanges momentum with laser pulses and reunites. The two camera windows count the arriving atoms by their fluorescence. Their summed counts measure how many reached the detector. The oscillating difference measures the interference. Adding a constant background can dilute this oscillation without rotating its phase.

## How many atoms must reach the camera?

Treat the reported widths as those of the effective Gaussian pulses. Keep the nominal pulse areas, the two-state transfer law and the measured spontaneous loss scale of 75 ± 10 recoils. Assume that the incident cloud and camera selection are common to all orders. Allow any velocity distribution times acceptance whose sum at opposite velocities decreases or stays level with distance from resonance, within ±16 mm/s. Count both intended exits equally. Allow arbitrary nonnegative background independent of the fringe phase. The measured contrast at two recoils requires at least 0.928986 of those two-recoil counts to come from the intended paths after giving the measurement two errors and an extraction allowance.

Every such velocity weight can be built from uniform intervals centred on resonance after taking its even part. Bounding the surviving fraction for each interval therefore covers all their mixtures. At 90 recoils the extra pulses must transmit at least 0.480919 of the two-recoil intended signal before spontaneous loss. [Derivation and numerical allowances](envelope.md) · [Verified bounds](verified.json) · [Measured values and printed curves](../count_results.json)

| Recoils | Measured count | Printed prediction | Generous upper count | Minimum at loss scale 55 | Minimum at 75 |
|---|---:|---:|---:|---:|---:|
| 16 | 0.589 ± 0.118 | 0.643 | 0.82906 | 0.58299 | 0.62394 |
| 30 | 0.271 ± 0.063 | 0.414 | 0.39814 | 0.38965 | 0.44631 |
| 60 | 0.174 ± 0.021 | 0.161 | 0.21713 | 0.18126 | 0.24012 |
| 90 | 0.06632 ± 0.00998 | 0.06255 | 0.08662 | **0.09020** | **0.13820** |

The upper column adds two errors and 0.5% for reading the figure. At the strongest allowed loss the 90-recoil lower limit exceeds the upper reading by about +0.00358. The coarse calculation already gives 0.08903. The bound includes time and velocity discretization and an arithmetic allowance checked by replay, without directed rounding. It gives no joint confidence level. The printed count prediction passes at 90 and misses by +2.27 measurement errors at 30. The earlier [60-recoil contrast constraint](../count.md) remains a separate test.

The authors normalize by the mean count after two recoils. As a sensitivity check, also allow the denominator to fall independently to 0.67464 using its own plotted spread. At 90 the excess then becomes −0.03820 at scale 55 and +0.00980 at 75. The former gives no exclusion. A changed launch, order-dependent losses, transfer between camera windows or coherent additional paths can also change the argument.

For the balanced analyzer the 90-recoil coherent RMS speed is at most 0.153255 mm/s under the same velocity assumptions. Pure velocity shear cannot reduce the amplitude to exp(−1/2) before 7.9866 µs. The measured Gaussian fit is 5.876 ± 0.741 µs, with upper endpoint 7.358 µs and printed prediction 6.900 µs. Comparing a fitted width to a first crossing assumes the fitted shape represents that crossing. Keep this timing diagnostic separate from the count bound.

## Where the other atoms land

The [trajectory test](paths.md) follows missed transfers through later resonances and propagates the first spontaneous recoil to the camera. It allows opposite-port contamination. Each order above two uses 243 settings per detection model, varying the launch spread, pulse spacing, aperture, blur and loss scale. The experiment does not specify the exact window masks or pulse spacing for these shots. Each calculation uses the matching two-recoil denominator. [Results with individual settings at each extreme](paths_results.json)

| Which atoms contribute at 90 recoils | Normalized count range | Peak contrast range |
|---|---:|---:|
| Intended pair only | 0.09734–0.25518 | 0.999997–0.999998 |
| Also missed transfers | 0.09796–0.25607 | 0.99111–0.99988 |
| Also atoms coasting after scattering | 0.12160–0.27163 | 0.73529–0.94543 |
| Measured ± one error | 0.06632 ± 0.00998 | 0.28500 ± 0.04000 |

For example, use 1 ms pulse spacing, 2 mm/s incident RMS, 2 mm half windows, 0.18113 mm blur and loss scale 75. Of 0.17591 total, 0.15216 comes from the intended pair, 0.00042 from missed transfers and 0.02333 from scattering. The fringe amplitude is 0.15216 and the contrast is 0.86500. These assumptions give count and contrast residuals of +10.97 and +14.50 measurement errors. The modelled timing crossing is 9.042 µs. The numerical search brackets a crossing by bisection and does not independently establish uniqueness.

For the last model at 90, subtracting three estimated sampling standard errors at every setting still gives minima of 0.12098 and 0.72959. The largest absolute changes on refinement were 0.00116 and 0.00403. These are sensitivity checks on a finite sample. Across all three models the contrast misses at every tested order above two. All 16-recoil counts pass. At 60 recoils 36 settings pass the count in each of the first two models and none when scattered atoms are also retained. No tested 30- or 90-recoil count passes. These comparisons use each point's two quoted errors. The two-recoil contrast control passes throughout.

## What the camera and laser controls measure

[Figure 3.6a](https://purl.stanford.edu/sr449qv1699) shows both exits in two separate 30-recoil shots. The [first extraction](overprint.json) counted three overprinted red markers twice. Using the 175 distinct locations changes the fitted red wavelength from 1.605 to 1.593 mm. The reported wavelength is 1.5 ± 0.1 mm. The −50 µs shot has fitted envelope width 0.629 mm and visibility 0.383. The +100 µs shot gives width 0.551 mm with no resolved fringe. Forcing a shared width of 0.571 mm changes the fitted wavelength to 1.763 mm. [All four traces, signed residuals and fits](profiles_results.json)

| Input to the spatial model | Red wavelength in mm | Red visibility | Blue visibility | RMS on omitted strips |
|---|---:|---:|---:|---:|
| Separate fitted widths | 1.593 | 0.383 | fixed to zero | 4.798 |
| Shared fitted width | 1.763 | 0.451 | fixed to zero | 4.817 |
| Imaging RMS 0.20 mm/s | 1.631 | 0.472 | 0.160 | 6.333 |
| Time-derived RMS 0.161 mm/s | 2.513 | 0.311 | 0.020 | 7.135 |
| Pulse calculation RMS 0.220 mm/s | 1.454 | 0.620 | 0.620 | 12.925 |

The last three assume a −3.5 µs gradient delay. The imaging value and the blue width imply blur of 0.181 mm. The pulse calculation already gives width 0.573 mm before any blur. Inverting the red shot alone would instead give 0.225 mm/s, blur 0.231 mm and delay −0.926 µs, with predicted blue visibility 0.081. That inversion uses the target data. The omitted-strip errors are in relative graph units over eight deletions. The figure supplies no uncertainty per marker.

In [Fig. 3.7](https://purl.stanford.edu/sr449qv1699) the experimenters kept the blue driving component fixed and varied the sideband balance. The six fractional contrasts exclude a constant, even allowing a common free level. Its required minimum 0.774 exceeds its allowed maximum 0.565 at two errors. At effective asymmetry +0.530 the contrast is 0.339 ± 0.113. A constant of one misses by +5.86 errors.

Use only that last point to calibrate a phase spread. A Gaussian phase model misses at +0.309 by +2.13 errors and at −0.178 by +3.70. A quadratic phase across two Gaussian transverse coordinates gives a contrast fraction 1/√(1 + (5.241 x)²). It passes the other positive settings but misses the negative setting by +2.33 errors. That shot also halved the carrier power. With fixed normalization a scale between 5.836 and 9.412 could cover all six after inspecting them. There is no common Gaussian scale across all six. Both families admit a scale on the positive settings alone. Contrast by itself cannot determine the sign of a phase correction.

## Consequence for gravity and the next test

The [independent transfer and optical study](transfer/README.md) now checks the 44-pulse preparation, the effects of neighbouring momentum states and the sideband control. The illustration lacks an integrated transfer calibration. Even independent selection on return leaves too many atoms at the central loss rate. Preserve the stronger-loss and floating-normalization alternatives.

Keep the [2022 tungsten comparison](../README.md#start-with-the-two-actual-runs) unchanged. At 8.95 cm the pooled upper reading is +0.244850 ± 0.038608 rad on the archive's ×13 scale. The corrected trajectory gives +0.355177 (+2.341 combined errors) and the published midpoint gives +0.290894 (+1.075). Keep both separate runs, the 4.31 cm failures, six wide controls and the occupation test. These earlier single-cloud measurements supply no signed shift for either 2022 cloud. The [registered regression](regression.json) gives no new parity credit.

The [independent transfer test on pp. 98–99](https://purl.stanford.edu/sr449qv1699) compares the split peaks after 44 full pulses and measures spontaneous loss separately with detuned pulses. Figure 3.2 stitches 36 exposures. The [single-shot follow-up](shots/README.md) uses the same camera populations at the exact red and grey delays in Fig. 3.4. Preserve the aliased coarse-grid result and the refined bounds. Keep the 90-recoil count and the two tungsten phases out of the calibration.
