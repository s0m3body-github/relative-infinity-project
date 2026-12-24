# Does the order of the illumination matter?

**20 December 2026. Frozen before the full runs.** These are retrospective sensitivity tests. The original measurements, fixed-depth fits and the first three constant-spread results were known. The latter moved the local 2.5, 5 and 15 ms errors from +0.076, −0.476 and +1.575 to −0.024, +0.211 and +0.710 reported widths. The wave calculation moved from +0.073, −0.482 and +1.553 to −0.027, +0.200 and +0.692. Source job `e40224fda17d46bea6edd4d1e2d5c3b1`. The [existing protocol](../series/README.md) gives the measured inputs and shared calibration. The [apparatus drawing](../../README.md#what-the-apparatus-drawing-says) constrains the nominal optical potential. We have no independent measurement of how the intensity sampled by a cloud varies with time.

## Separate history from the instantaneous intensity distribution

Start in a thermally occupied trapped state for the **first** depth. At a complete winding change only the long lattice intensity. Hold it fixed over the second half of the protocol. Preserve the same spatial grid, stored state, winding speed, trap and detector. The two time levels of the local update both continue through the change. The wave calculation continues its complex state. No rethermalization, phase reset or extra dwell is allowed. Split the two-cycle records after cycle one, and the six-cycle 50 ms checks after cycle three. Pass through every original exposure. Reuse earlier diagonal records when their clock and updates allow it. Switching is an explicit apparatus hypothesis. It could approximate an imposed change in drive amplitude. It does not reconstruct the unobserved trajectory of an atom across the original beam.

Label the depths L, M and H at 97%, 100% and 103% of the nominal value. Use 30 nominal recoil energies on the speed curve and forward transfer, 40 on the sliding transfer. With the exception of the original all-M control, every history uses the same marginal weights (1/4, 1/2, 1/4) in both halves. Combine pixel counts first and fit once.

| Alternative | Joint paths and weights |
| --- | --- |
| Fixed spread | LL, MM and HH with the marginal weights |
| Independent redraw | Each ordered pair receives the product of its marginal weights |
| Opposite | LH, MM and HL with the marginal weights |
| Cycle | LM, MH, HL and MM, one quarter each |
| Reverse | ML, HM, LH and MM, one quarter each |
| Undirected | Equal mixture of the cycle and its reverse before fitting |

The cycle pair shares the same mean, variance, lag product, unordered transitions and absolute jump distribution. **Cycle minus reverse** tests the sign of a drift through the three levels. A second contrast is **redraw minus fixed**. A third is **opposite minus fixed**. Retain the predicted change in the fitted displacement or slope, the raw centroid, initial width, transverse fraction, image history and potential step work. The latter is the expectation of the final minus initial optical potential on the normalized state at the switch, in recoil units. A positive value means the external switch supplied energy. It excludes continuous work during the phase sweep. Equal intensity histograms need not give equal conditional work. A sudden finite change of potential does not reset momentum. The symmetric local amplitude is a finite-step estimate at the boundary.

## Interpretation and controls

For both laws keep all nine two-cycle displacements, both 50 ms slopes, signed errors defined as **prediction minus observation**, the two-width criterion and all five original preparations. The equal mixture is primary. Always retain the separate ten-atom width failure. Report the other nine controls separately from 5 and 15 ms. The nominal archival control must reproduce the published project scores. Assess the common-step implementation separately. Never choose a different history for each speed.

Repeat 5 and 15 ms using reversed winding, the 20 × 14 grid, a halved step there, and 24 × 18 spatial resolution. Compare mirror predictions with their sign reversed and exchange the two displaced cameras. Shift the energy reference for the local method at the same update count. The local and wave evolutions share the driven Hamiltonian. For each of the two primary speeds report the signed order contrast, the difference between the two laws, time and space changes, energy-origin and reflection effects. A numerical effect that vanishes on refinement supplies no evidence for a new mechanism. Compare the size with one reported measurement width as a scale only. These contrasts have no independently measured paired errors. An order effect shared by both mechanisms motivates apparatus studies. It cannot alone select a theory. A new measurement of intensity history and work would be needed for attribution.
