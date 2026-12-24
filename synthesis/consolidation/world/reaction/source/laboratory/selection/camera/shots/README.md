# What the individual Stanford shots rule out

23 December 2026 · [Earlier transfer tests](../transfer/README.md) · [Raw coordinates and method](protocol.md) · [Node results and reproduction](runs.md)

**A detector imbalance can explain the average division of atoms between the two ports. It leaves the main contrast discrepancy intact.** At 90 photon recoils the 20 near-peak shots span just 0.2731 in the fraction of atoms recorded in the first port. Even the finite camera that accepts missed transfers and scattered atoms has a predicted underlying swing of at least 0.6439 before unequal gains. Random phases can make a short observed sequence narrower than the underlying swing. The probability bounds below quantify how much this could help.

This is a test of the light, atom and detector assumptions in the [2015 experiment](https://www.nature.com/articles/nature16155). The signed gravity comparison on tungsten is a separate experiment. The observations here cannot supply a signed correction to that phase.

## Start with the camera record

The two light pulses that split and recombine an atom couple neighbouring momentum states. Each intervening pulse can transfer the atom to another state. At the final exposure the surviving paths share one vibration phase across the cloud. The detector sums the light in two windows, then records the fraction P₁ = N₁/(N₁ + N₂). Adding atoms before this division can dilute interference. Independent errors added afterwards have a different effect. The fraction alone cannot recover the absolute atom count.

[Overstreet, chapter 3, Figs. 3.4 and 3.5](https://purl.stanford.edu/sr449qv1699) supplies 156 plotted fractions and 30 timing markers. These are digitized figure coordinates. The two figures overlap. There are 18 displayed shots per colour at two recoils and 20 per colour at each other order shown. Use the grey off-peak sample deviation for w, then apply the authors' phase-averaged likelihood to the displayed red group. The uncertainties below are local estimates including first-order propagation of the estimated w. The right column uses the published peak and its own error.

| Recoils | Grey / red delay (µs) | Grey mean | w | Red range | Red contrast estimate | Published peak |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 2000 / 0 | 0.50877 | 0.01300 | 0.97425 | 0.974 ± 0.020 | 0.970 ± 0.020 |
| 30 | 100 / −15 | 0.50033 | 0.02508 | 0.63533 | 0.631 ± 0.033 | 0.620 ± 0.035 |
| 60 | 100 / 0 | 0.51482 | 0.02121 | 0.35071 | 0.316 ± 0.022 | 0.290 ± 0.035 |
| 90 | −50 / +1 | 0.52547 | 0.02757 | 0.27309 | 0.221 ± 0.024 | 0.285 ± 0.040 |

At 90 the example at +1 µs has √8 s = 0.23815. The largest timing marker is 0.26607 at zero. The authors estimate peak contrast at the highest point. Treating the +1 group as that peak would create a spurious disagreement. Its estimate changes to 0.226 with a grey-calibrated relative gain. The noise, offset and gain alternatives span 0.206–0.245. The grey mean's individual 95% Student interval is 0.51257–0.53837 under independent normal noise.

Five of the six overlapping scatters match to within 0.000008 using sample deviations and triangle bounding boxes. **At 30 recoils and −15 µs the trace gives 0.634617 and the timing plot gives 0.620814.** Replacing the divisor 19 with 20 gives 0.618548 and spoils other matches. Keep the discrepancy and repeat the scan comparison with each value. The archived [coordinates, independent marker checks, likelihood profiles and timing fits](trials_results.json) include both triangle conventions. The earlier order-16 measurement remains in the comparison without a displayed trace.

## How likely is a sequence this narrow?

Take independent uniform phases in unselected shots. Allow any additive readout errors independent of the phases, including correlated errors between shots. For every candidate find the smallest possible underlying swing over delay centres from −3.5 to 0 µs. Bound the chance of all shots falling in the observed range plus 0.0001, allowing for the phase dependence of the denominator. The gain sensitivity admits the entire interval inferred from each off-peak mean under its stated assumptions. Each entry below gives the **largest upper bound** across the tested preparations for that trace. [Proof and delay bound](range.md) · [Multi-state results](range_results.json) · [Finite-camera assumptions](windows.md) · [Refined results](refine_results.json)

| Preparation | 60, equal gains | 60, gain sensitivity | 90, equal gains | 90, gain sensitivity |
|---|---:|---:|---:|---:|
| Multi-state pulses, two intended paths | 4.71 × 10⁻⁶ | 1.47 × 10⁻⁵ | 2.08 × 10⁻⁶ | 1.19 × 10⁻⁵ |
| Two-state pulses, finite windows including missed and scattered atoms | 1.09 × 10⁻⁵ | 2.38 × 10⁻⁵ | 5.51 × 10⁻⁶ | 2.04 × 10⁻⁵ |

The first calculation uses all five pulse conventions and six incident spreads with balanced off-peak calibration. The second uses a distinct two-state pulse model and 243 combinations of incident spread, spacing, window, blur and loss scale. It allows opposite-port leakage and residual off-peak signal. The lower limits before gain are 0.8845 and 0.7410 for the two intended paths, and 0.7798 and 0.6440 with both extra contributions, for 60 and 90 respectively. The two- and 30-recoil range tests are inconclusive across the whole grid.

One fixed relative gain can overlap the four grey intervals in 54 of 243 settings with intended atoms alone, 162 with missed transfers, and 225 with scattered atoms also included. At 1 ms spacing, 2 mm/s launch spread, 2 mm half windows, 0.181 mm blur and loss scale 75 the last model allows a shared ratio of 1.0127–1.0572. The allowable gain changes the range probability very little. Its original 90-recoil count is 0.17591 against 0.06632 ± 0.00998. [Original count and normalization controls](../README.md)

These are conditional statements about each ensemble. The selection of example traces is unknown. A phase-sensitive cut, nonuniform or correlated phases, changes in the interacting cloud or nonlinear imaging can alter the conclusion. The assumed gain intervals have no joint coverage guarantee. The quoted small numbers must not be multiplied across panels or treated as the probability of a gravity theory.

## Why the timing estimate alone can mislead

Reconstruct √8 times the sample deviation at each actual delay and fit the published additive Gaussian. With independent amplitude noise the root of the population variance instead gives √(C² + 8w²) for a sinusoid. The two fits produce different widths on the same scan. The following times are in µs. The signed differences use the original measurement bars for the printed prediction. The independently imaged velocity uncertainty remains a separate input.

| Recoils | Published fitted time | Reconstructed fit | Quadrature fit, free floor | Quadrature fit, grey w | Printed prediction | Signed difference in errors |
|---|---:|---:|---:|---:|---:|---:|
| 30 | 25.692 ± 1.928 | 25.694 | 28.612 | 29.506 | 20.695 | −2.595 |
| 60 | 11.974 ± 1.691 | 11.974 | 14.550 | 17.999 | 10.349 | −0.961 |
| 90 | 5.876 ± 0.741 | 5.877 | 7.158 | 7.450 | 6.900 | +1.382 |

[Draw 20 shots per delay](sampling.md) and apply the same fit to 512 simulated scans per setting. Separately compare the squared scatter at all delays against 16,384 simulations per setting using the exact variance of the sample variance. Here are the 90-recoil results at −3.5 µs centre and the measured grey noise. The last column counts simulations with a whole-scan discrepancy at least as large as observed. The shorter pulse convention also changes the assumed incident spread, so this comparison cannot isolate the effect of pulse width.

| Model at 90 | Peak source | Median fitted time and middle 95% (µs) | Whole-scan exceedances |
|---|---|---:|---:|
| Maximum transfer, 2 mm/s | Predicted | 8.63 [7.15, 10.50] | 0 / 16,384 |
| Short pulses, 8 mm/s | Predicted | 6.22 [5.35, 7.18] | 0 / 16,384 |
| Maximum transfer, 2 mm/s | Adjusted to observation | 7.83 [5.72, 10.22] | 226 / 16,384 |
| Short pulses, 8 mm/s | Adjusted to observation | 5.60 [4.43, 7.02] | 913 / 16,384 |
| Gaussian using printed time | Adjusted to observation | 5.80 [4.56, 7.29] | 1,242 / 16,384 |

The short pulse example reaches the fitted width while missing the whole scan. Conditioning on the observed peak absorbs most of the contrast loss by construction. The figures depend on timing origin and noise calibration. With centre zero the last two rows fall to 37 and 67 exceedances. Excluding both displayed delays at −3.5 µs centre leaves 358 and 493. Zero observed exceedances has a plus-one rank of 1/16,385. The [first run](sampling_results.json) retains all 1,657 infeasible fit starts. [Projecting just the starting values into their parameter box](refit.md) restored every fit and left all variance scores unchanged. Use the [corrected widths](refit_results.json) for the original unattenuated models.

## A separate problem in the off-peak noise

At 30 and 60 recoils all 16,384 simulated discrepancies per setting were smaller than the observed one at the grey noise scale. This also happened for the conditional Gaussian with the printed time. The 60-recoil markers at −100, −70, +70 and +100 µs are 0.09073, 0.11233, 0.13860 and 0.05998. The extreme variance ratio is **5.339**. Under independent Gaussian errors with any one common scale and zero residual fringe the probability of at least that ratio among four groups is **0.00320**. The corresponding 30 and 90 diagnostics give 0.247 and 0.184 for their own groups.

For w ≥ 0.020, allowing the modelled residual fringe, unequal gains and every finite-camera choice gives an upper bound of **0.00408** at 60. The [first grid](windows_results.json) aliased fast phases. [Refining the velocity grid](refine.md) while holding the archived zero-delay populations fixed changes the final off-peak excursion bounds by less than 0.000002 and the tightened probability by less than 0.000004 between the last two grids. The far-delay check was chosen after seeing the scatter. It does not identify a physical cause. This shared difficulty in predicting individual markers leaves the original fitted-time comparison intact.

## Consequence for the world model

Keep the [8.95 cm upper phase](../../README.md#start-with-the-two-actual-runs) at +2.341 combined errors against +1.075 for the published midpoint. Preserve both runs, the 4.31 cm failures, six wide controls and both population contrasts. The [registered replay](regression.json) gains no new parity result. Uniform vibration phase, the Bragg transfer law, incoherent loss and stable electronic response are independent assumptions in this diagnostic.

The [trial order and spatial follow-up](sequence/README.md) checks independent phase draws, a slowly wandering mirror and both ports in Fig. 3.6. A shared random walk scaled by recoil order conflicts with the two-recoil and higher-order observations under the stated assumptions. At 30 recoils the total signal depends strongly on the camera mask. Keep the separate 30-recoil discrepancy and the possibility that the published examples were selected. The missing paired absolute counts would distinguish a change of atom number from noise added to the fraction.
