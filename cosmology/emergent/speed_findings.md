# A special scalar speed for slowly translating matter

24 December 2026 · [Frozen predictions](speed_forecast.md) · [Derivation](scalar_speed.md) · [Measured momentum and gradients](scalar_speed_results.json) · [Assignments](scalar_speed_assignments.csv) · [Collection](runs.md#scalar-speed-and-clock-history)

**The author's speed prediction follows from the model's conserved momentum and static stress.** It applies to localized stationary profiles on a regular branch moving sufficiently slowly. It separates the ratio of passive charge to inertia from the ratio of passive charge to rest energy. The directly observed trajectories still depend on how the centre is defined.

## The factor of three and the pressure correction

The [earlier study](scalar_inertia.md) used matter speed one and scalar speed \(s=0.5\), as inferred from the rounded numbers. It contained the stationary charge and travelling inertia formulas separately. The new observation is what happens when only the scalar time kinetic coefficient varies. The [forecast](speed_forecast.md) was committed at 9e85f28 before this variation.

Write \(G=2E_{\rm gradient}\) and \(B=LP_0\), where \(P_0\) is the signed static stress. At zero imposed background, constant nonlinear coupling and fixed individual charges,
\[
 S=E-B+G,\qquad M=E+B+(s^{-2}-1)G,
\]
\[
 M-E=(s^{-2}-1)(S-E)+s^{-2}B.
\]

Thus at 0.5 the correction to \(M-E=3(S-E)\) is \(4B\). At \(s=1/\sqrt2\) it follows that \(M-S=2B\). For isolated profiles with zero boundary pressure, **\(S/M=1\)** independently of the size of the gradient energy. The result extends conditionally to any number of co-moving components satisfying the same stationary and stress identities. Their internal frequencies need not agree. Unequal propagation speeds leave a preferred frame.

## All five predictions, in their original order

These are first minus second for \(Q/4=0.60,0.85\), stationary load 0.003741800, circumference 384, 96 cells per unit. The stationary energy functional is identical at all speeds. \(S\) is measured by integrating the matter source. \(M\) is obtained from the slope of independently solved signed travelling momentum, extrapolating in velocity. The pressure identity is a separate check.

| Speed | Frozen prediction | Computed S/M difference | Computed minus forecast |
|---|---:|---:|---:|
| 0.5 | +4.6408 × 10⁻⁵ | +4.640889 × 10⁻⁵ | +8.91 × 10⁻¹⁰ |
| 0.6 | +1.8051 × 10⁻⁵ | +1.804871 × 10⁻⁵ | −2.29 × 10⁻⁹ |
| \(1/\sqrt2\) | ≈ 0 | −3.9960 × 10⁻⁹ | −4.00 × 10⁻⁹ |
| 0.8 | −1.0155 × 10⁻⁵ | −1.016046 × 10⁻⁵ | −5.46 × 10⁻⁹ |
| 1 | −2.3214 × 10⁻⁵ | −2.322070 × 10⁻⁵ | −6.70 × 10⁻⁹ |

The sign and scale predictions hold. The rounded entries came with no error bars. At the predicted speed the contrast in \(S/E\) remains −2.32187 × 10⁻⁵. The small finite-ring difference in \(S/M\) has a last spatial mesh change of 4.42 × 10⁻¹². For clock A the measured \(M-S=-2.74403\times10^{-8}\) agrees with \(2B\) within \(7\times10^{-13}\). The original momentum slopes still have finite velocity error. Differences between successive lower-order slope estimates reach 7.42 × 10⁻⁸ in mass in this group. A [finer velocity comparison](speed_review.md) tests their extrapolation.

## Varying the material and the domain

The spread below is the maximum minus minimum \(S/M\) over ten single profiles at the predicted speed. The last column also includes two jointly equilibrated pairs. Readings are numerical residuals on the finest grid. The smallest ones are sensitive to differentiation and roundoff.

| Load | Length | Ten-clock spread | Largest absolute departure from 1 including composites |
|---|---:|---:|---:|
| 0.003741800 | 128 | 1.16 × 10⁻⁵ | 4.23 × 10⁻⁵ |
| 0.003741800 | 384 | 7.74 × 10⁻⁹ | 2.83 × 10⁻⁸ |
| 0.003741800 | 768 | 1.41 × 10⁻¹³ | 2.50 × 10⁻¹³ |
| 0.05 | 128 | 1.55 × 10⁻⁴ | 5.65 × 10⁻⁴ |
| 0.05 | 384 | 1.03 × 10⁻⁷ | 3.78 × 10⁻⁷ |
| 0.05 | 768 | 8.02 × 10⁻¹³ | 2.36 × 10⁻¹² |
| 0.5 | 128 | 1.55 × 10⁻³ | 5.68 × 10⁻³ |
| 0.5 | 384 | 1.03 × 10⁻⁶ | 3.78 × 10⁻⁶ |
| 0.5 | 768 | 7.20 × 10⁻¹² | 2.58 × 10⁻¹¹ |

## What actually moves under an incident gradient?

For the primary pair at \(1/\sqrt2\), the weakest reversed gradient, and t = 24, the normalized impulse contrast drops from +2.329 × 10⁻⁵ to +5.817 × 10⁻⁶ to +1.451 × 10⁻⁶ as the grid doubles twice. This is unresolved against the last mesh change. A different result is obtained by tracking location. At 96 cells per unit with an eight-unit half-window, the full energy centroid acceleration contrast is +0.00061607, the centroid excluding incident interaction energy gives −0.00000659, and the conserved charge centre gives +0.012068. Reducing the slope fourfold barely changes the full energy reading. Pressure cancellation in \(S/M\) leaves open how deformation and interaction energy move those centres.

## Composition curvature

The [analytic differentiation](speed_review.md) on the charge contour at fixed energy gives \(D''=+5.879897\times10^{-7}\) and \(dC/dQ_1=-7.126508\times10^{-7}\) at the primary stationary zero. The charge coordinate is \(Q_1\), with no division by four. Direct differentiation of the integrated source and the derivative of \(-\omega_1 C\) agree within 1.1 × 10⁻¹⁵ at orders 112, 160 and 208. A direct matched-energy second difference at charge spacing 0.004 gives +5.87919 × 10⁻⁷. The cancellation is consistent with a quadratic minimum along that contour. The [first search records](speed_review_early.json) contain no bracket for simultaneous vanishing of the first and second derivatives in the order-160 scan. A finite sign scan does not exclude other roots.

## Time-stretch readings

The [separate replay](slow_history.md) keeps the original expanding preparation with load 0.5 and scalar speed 0.5. Its unstretched version reproduces the archived measurements within 3.3 × 10⁻¹⁴. The [individual job records](slow_history_early.json) precede the [completed comparison](record_findings.md), which includes the slowest grids, sampling errors and intercept sensitivity.

| Stretch | Forecast, ppm | Signed extremum, ppm | Cycle of extremum | Matched original cycle 14, ppm |
|---|---:|---:|---:|---:|
| 1 | +1057.5 | +1057.54 | 14 | +1057.54 |
| 2 | +264.4 | +636.77 | 30 | +122.38 |
| 4 | +66.1 | −215.79 | 95 | +148.39 |
| 8 | +16.5 | −173.77 | 5 | +138.66 |
| 16 | +4.13 | −189.04 | 9 | +136.72 |
| 32 | +1.03 | −192.71 | 19 | +136.28 |
| 64 | +0.258 | −194.46 | 38 | +136.15 |

The 96-cell signed extremum changes location. At 32× the same extremum statistic on 48 cells per unit is −191.55 ppm. The phase contrast over the original cycle-14 window remains positive. Neither reading follows the frozen inverse-square table. At 16×, replacing the full spatial history by its uniform centre value reduces the finest-grid extremum to +4.81 ppm. Imposing the spatial mean gives +2.20 ppm, and the constant-field control gives +2.15 ppm. Those small controls have substantial mesh sensitivity. The contrast with the full history points to spatial structure across the profiles.

**The spatial equilibrium calculation predicts the slow replay.** For the same recorded field, solve for static profiles at fixed charge at every quarter unit and integrate their frequencies. No time-varying clock data enter that solve. At 32×, both order 64 and 96 on the 96-cell history predict −193.23 ppm at cycle 19, compared with −192.71 ppm at the same cycle in the evolving replay. The mapped cycle-14 prediction is +135.98 ppm against +136.28 ppm. Replacing the spatial field by its centre value in the order-64 equilibrium calculation gives a peak below 0.001 ppm. These [independent profile solves](speed_review_early.json) share the field history. They point to differences in how the two extended profiles sample a nonuniform field. At 64× the spatial calculation predicts −193.50 ppm at cycle 38. The 48- and 96-cell evolving results are −195.20 and −194.46 ppm at cycle 38.

At 32× the fixed apparatus gives a first line shift of −0.001007, while the lengthened baseline gives +0.002353. Matched radar growth is +2.11874% against +2.11969% at 1×. The sign difference illustrates why the observation must specify the travel path. A nonzero asymptotic drift is still a hypothesis. The slower histories are externally prescribed, and the different speed law has yet to produce a common autonomous cosmology and universal trajectories. No empirical GR/SR parity claim follows.

## Scope of universality

| Question | Current evidence |
|---|---|
| I. Can a pair have equal equilibrium slopes? | One pair cancels near 0.003741800 at length 384. |
| II. Do all compositions share that equilibrium response? | The other 44 tested pairs have resolved contrasts at that input. |
| III. Do clocks track a changing field together? | Finite-frequency differences persist. Spatially varying frozen equilibria also differ during the replay. |
| IV. Do accumulated phases agree? | The [earlier answer](path_findings.md) depends on calibration. [Bilateral comparisons](signal_comparison.md) and [long recovery](closed_pulse.md) test different records. |
| V. Do bodies have the same mechanical response? | The special speed gives unit S/M on the isolated branch. Actual centroid acceleration remains detector-dependent. |
| VI. Is this a relativistic law for arbitrary observers? | Two distinct propagation speeds leave a preferred frame. |
| VII. Can the autonomous cosmology satisfy these requirements jointly? | Open. Prescribing a slow history and changing the kinetic term are separate tests. |
