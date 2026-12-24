# Which changes in the Stanford signal can be shared across shots?

The [horizontal fringe study](../../../../response/README.md) follows the actual reversal and source-switch protocol of the 2022 experiment. The integrated population fractions below concern the earlier optical sequence.

23 December 2026 · [Observations and earlier failures](../README.md) · [Computational record](runs.md) · [Kovachy et al.](https://www.nature.com/articles/nature16155) · [Overstreet, chapter 3](https://purl.stanford.edu/sr449qv1699)

**One common Gaussian random walk in mirror acceleration cannot account for both the rapid two-recoil changes and the small 60- and 90-recoil ranges under the tested transfer laws.** The spatial images point to another uncertainty. The same oscillating cloud can give substantially different total signals depending on which pixels are counted. The archived figure supplies no mask for the timing scan.

A minimal local description needs both intensities. At each position the two exits can exchange atoms as the relative phase changes. In an ideal complementary image the sum S measures the common envelope. The difference is proportional to S times a sinusoid. Opposite local changes can cancel on integration. Apply the detector acceptance to each intensity, then form the population fraction. An unknown phase or an extra constant in the fraction cannot represent all of these operations.

## Does the displayed trial order carry a signal?

We used all 156 fractions, preserving the eight series separately. The strongest feature is a high stretch at trials 8–12 in the 90-recoil grey group. A within-trace permutation scan gives a tail frequency of 0.02051, including the search over positions and lengths. Across all 40 order checks the smallest Holm-adjusted value is 0.8203. Both readings of the figure give the same leading result. There is little evidence for drift from these tests alone. Exchangeability cannot establish a uniform vibration phase or linked noise in separate groups. [Protocol](protocol.md) · [All permutation, run and drift results](order_results.json)

## A stronger restriction from the two-recoil control

Give each trace any starting phase and constant drift. Let the random increment have Gaussian standard deviation s at two recoils, scaling by r under a shared acceleration process. For a constant-rate sinusoid each point and its two neighbours satisfy a linear relation. Minimize its normalized error over every constant drift and remove an arbitrary offset. The observed distance is 0.67812. Allow 0.02714 per fraction for the departure of the intensity ratio and gain from a pure sinusoid, plus 0.00005 extraction error. Use the two-recoil grey group to bound independent Gaussian readout noise at the same scale in the red group.

At high orders the conditional phase density around the circle sets a separate upper limit from the observed ranges, even with arbitrary phase-independent additive errors. Give each of the three one-sided limits a tail allowance of 0.05/3. No independence between orders is needed for this union bound.

| Recoils | Observation | Conditional constraint on random phase per trial | Largest compatible response ratio to two recoils | Expected ratio for the same acceleration history |
|---|---|---|---:|---:|
| 2 | Ordered red sequence | s ≥ 0.15844 rad | 1 | 1 |
| 60 | Range 0.35071 | r s ≤ 1.78274 rad | 11.25 | 30 |
| 90 | Range 0.27309 | r s ≤ 1.76720 rad | 11.15 | 45, or about 40 from the reported sensitivities |

Even allowing a two-recoil noise deviation of 0.060 gives ratio limits of 25.29 and 25.07. At 0.10 the lower bound disappears. These results condition on unselected trials, fixed optical limits, independent Gaussian increments and transfer of acceleration statistics across runs. They leave changes in vibration, correlations of other kinds, selection and phase-dependent readout open. The two high-order traces retain their different actual delays.

With maximum transfer and 0.16 rad steps at two recoils, zero drift and the scaled increments, none of 32,768 simulations at either high order gave such a narrow range. Keeping steps fixed in radians instead produced 21,718 and 16,417 narrow examples. That particular input also failed to match the two-recoil sequence in every simulation. The [analytic test](motion.md) covers arbitrary constant drift. [All controls including attenuation calibrated on the peaks](motion_results.json)

## How well does one port predict its partner?

At 30 recoils take the background, relative gain and position calibrations from the +100 µs image. Fit one port at −50 µs and predict the withheld port. Reverse the roles. The following RMS errors pool both directions over 89 red markers. The plot units have no independent statistical uncertainties. Peak-conditioned rows use the observed peak 0.620 and carry no credit for predicting that amplitude.

| Red input | Complementary partner | Same-sign partner | Smooth partner |
|---|---:|---:|---:|
| Imaging 0.20 mm/s, origin 0, peak conditioned | 8.67 | 17.90 | 9.67 |
| Imaging 0.20 mm/s, origin −3.5 µs, peak conditioned | 10.43 | 17.85 | 9.79 |
| Imaging 0.16 mm/s, origin −3.5 µs, peak conditioned | 11.13 | 13.50 | 9.69 |
| Selected pulse width, origin −3.5 µs, peak conditioned | 9.77 | 20.99 | 9.53 |
| Selected pulse width, origin −3.5 µs, predicted peak | 14.53 | 26.54 | 11.04 |
| Free width, period and amplitude | 47.22 | 17.14 | 22.28 |

The central imaging examples favour opposite signs over common illumination. They disagree on whether a smooth partner performs better. The selected pulse example already gives a cloud wider than the blue profile before blur. The free upper-only fit reaches the 3 mm wavelength limit and predicts the lower port badly, with RMS 66.82. The reverse prediction gives 6.57. Fitting both together gives 3.72 in sample. Keep the failed prediction. [Input rules and timing inequality](ports.md) · [Point residuals, strip deletions and alternative fits](ports_results.json)

## Compare the image with the timing measurement at the same delay

The −50 µs scatter is 0.175923 and the +100 µs control is 0.070950 in units of √8 times the sample deviation. For 20 shots with arbitrary phases, a stable profile and independent Gaussian errors at a common unknown scale, the two-group bound requires a total swing of **at least 0.04924 at the 5% diagnostic level**. At 1% it requires 0.03617. The separate 60-recoil noise discrepancy cautions against assuming stationarity. The images may also be examples from the timing data. The diagnostic has no independent replication status.

The joint red Gaussian fit gives 0.01697 over the whole image. The older fit with a shared red and blue width gives 0.05701. To test that dependence, take the measured sum as the light envelope and predict the difference in withheld strips. At the reported 1.5 mm wavelength and a 1.5 mm half-window, the blue-calibrated relative RMS falls from 0.14266 to 0.03419 on the red shot. On the blue control it rises from 0.03061 to 0.03233. Local visibility is 0.3653 on red and 0.0071 on blue. The red swing integrated over this window is only 0.02099. The shared markers and interpolation make this a conditional shape check. [Measured-sum method](flux.md) · [All apertures and registrations](flux_results.json)

Hold the full-profile local visibility fixed for each wavelength. Let the mask have uniform acceptance across the central region and any outward-decreasing tails up to 1.75 mm on either side. Use the same mask on both registered ports. The [continuous numerical bound](aperture.md) covers every wavelength from 1.4 to 1.6 mm and each of nine fixed choices of background, relative gain and registration.

| Uniform central half-width | Mask family | Largest sampled swing | Upper bound |
|---|---|---:|---:|
| 1 mm | Symmetric | 0.02456 | 0.02494 |
| 1 mm | Allow unequal edges | 0.03747 | 0.03802 |
| 0.75 mm | Allow unequal edges | 0.07253 | 0.07357 |

No mask in the first two families reaches the 5% requirement. The asymmetric bound does not exclude the 1% requirement. A symmetric 0.75 mm window at 1.6 mm wavelength gives 0.07253 with blue calibration, a conditional example selected after seeing the comparison. The actual aperture, positions outside the measured interval, variation of visibility within the image, and exposure-to-exposure changes remain uncertain. [Witnesses and resolution bounds](aperture_results.json)

## Consequence for the world model

Keep both 2022 tungsten runs and the [8.95 cm upper result](../../../README.md#start-with-the-two-actual-runs) at +2.341 combined errors against +1.075 for the published midpoint. Preserve the 4.31 cm failures, six wide controls and both occupation contrasts. These 2015 measurements determine no signed correction to the later gravity experiment. The [updated 52-entry register](regression.json) reflects earlier lunar and hydrogen work. This study adds no parity pass.

A common centred 0.75 mm window already falls under the [earlier count bound](../../envelope.md) for unimodal velocity acceptance without transfers between windows. The two-state pulse model then predicts at least 0.09020 at 90 recoils even at the strongest tested loss, above 0.08662. Keep the floating-denominator alternative and the 30-recoil reference miss.

Next test whether the same light field can change which atoms reach each window, their velocities and their phases together. Include the 0.75 mm example, transfers between windows and the measured sideband controls. Require one detector prescription to predict the independent port sum, two-recoil control and higher-order measurements. Seek the actual masks and simultaneous port totals before treating a surviving window as a measured input.
