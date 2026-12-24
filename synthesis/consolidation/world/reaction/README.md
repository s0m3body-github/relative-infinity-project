# Can we remove the internal delay from the binary source?

**[Follow-up at identical calibration](../status.md#does-the-choice-of-radiation-law-matter)** On the J1757 grid, 114 settings pass with GR and prompt emission alone and 86 with storage alone. The three nominal dispersion estimates miss for all three laws. [Protocol](matched-protocol.md) · [Examples and signed differences](matched.json)

23 December 2026 · [Protocol](protocol.md) · [Derivation](derivation.md) · [Reproduction and job IDs](runs.md) · [Published model](../README.md)

**Yes, for the current leading-order comparison.** Use the relative position, velocity and masses to compute the source, propagate the emitted wave, and apply the recoil to the orbit. A second implementation stores half the outgoing signal for one orbital crossing and turns its planar components by twice the elapsed mean orbital angle. Both retain every required decision under the original calibrations. The version without internal storage requires no return fraction, storage time or rotating memory. It still has finite propagation time from source to receiver.

This makes **prompt emission the simplest working baseline**. Retain the delayed version as a testable alternative. The initial gravitational coupling, existence of a metric, transverse modes, stellar material inputs and the near-field approximation remain assumptions. In the prompt limit the effective equations coincide with the familiar leading radiation reaction in the chosen coordinates. This result gives no independent preference for a microscopic mechanism.

## How the orbit changes

The old preview integrated power over a given orbit. The [forward calculation](evolve.py) starts with a separation and two velocity components. The same quadrupole now generates work and torque. The first variation gives the change in orbital energy, angular momentum and both components of the eccentricity vector after one orbit. A second method [integrates the signed forces and compares the waves](law.py). The five tests of the periodic calculation and three independent evolution tests passed.

The [125-job comparison](periodic.json) included both long delays, reversed rotation, inertial storage, free propagation, a receiver-only filter and the measured eccentricity and delay endpoints. The largest normalized discrepancy across the accepted balance identities was 8.18 × 10⁻¹⁴ or less. Changing the receiver while leaving the source prompt failed the balance for eccentric sources. The old long delays still miss. The [191-job integration](forward.json) used three time resolutions and both signs of two trial strengths. The largest normalized error across the four final element changes was 2.06 × 10⁻⁸ or less for the first variation and 1.10 × 10⁻⁷ or less for extrapolated finite differences. These are refinement diagnostics, with no bound on omitted higher physics.

**The angular momentum balance needs two storage terms.** A line integral tracks the signal in transit. A signed term joining the present and returning quadrupole derivatives tracks their relative orientation. The [pulse test](test_reaction.py) closes at every step with rational arithmetic and an empty final line. Dropping that term leaves a peak discrepancy of 9.7 in the dimensionless pulse. Changing the rotation while reading a stored value also breaks the derivative identity. The constant bearing rate is supplied externally in the stored variant.

## What the instruments constrain

[Both preparations and the original criteria](selection.json) · [Source measurements, corrections and distances](../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/observations.md) · [Original comparison tables](../edition.json)

Each row gives the period derivative and the central prediction minus observation. The prompt reaction reproduces the leading GR result to the displayed precision. Units are fs/s except for J0737 and J0651, in 10⁻¹² s/s. The J0651 rows use one widened timing interval [−9.5225, −8.4557] and zero spin.

| System | Measurement | Prompt / GR | Stored | Prompt residual | Stored residual |
|---|---:|---:|---:|---:|---:|
| B1913+16 intrinsic | −2398 ± 4 | −2402.628 | −2402.355 | −4.628 | −4.355 |
| J1757−1854 apparent | −5282 ± 2 | −5294.670 | −5293.912 | −12.670 | −11.912 |
| J0737−3039 corrected | −1.247782 ± 0.000079 | −1.25049991 | −1.25049938 | −0.00271791 | −0.00271738 |
| J2222−0137 intrinsic | −14.3 ± 7.6 | −7.97599 | −7.97599 | +6.32401 | +6.32401 |
| J0651 central Brown | −8.98671 | −7.70258 | −7.70258 | +1.28413 | +1.28413 |
| J0651 timing-selected | −8.98671 | −8.93092 | −8.93092 | +0.05580 | +0.05580 |
| J0651 earlier broad example | −8.98671 | −11.65583 | −11.65583 | −2.66912 | −2.66912 |

J1757 and J0737 miss at the central inputs for both laws. J1757 permits the original range of distances, proper motions, masses and Galactic potentials. J0737 permits the original projected-axis and inclination ranges with continuous interpolation between the stated endpoints. The J2222 central Shapiro input suffices. For J0651 the timing-selected example remains conditional and the earlier broad example loses its former pass. The original nominal masses, spin choices, 1,600 optical states, eight successful and eleven adverse arrivals remain [separate controls](../README.md#what-still-matters-for-j0651).

The [selection replay](audit.py) substitutes the reaction in the four eccentric comparisons and uses the circular identity at the other instruments. The stellar spin and detector reductions remain as in the preview. Both laws preserve 49 direct whole cases, 13 replacements among them, 19 component decisions and one conditional calibration in each preparation. Three shared whole-case misses remain. The reported counts overlap. Many comparisons reuse trajectories or other reductions. The full [private regression](regression.json) passed 976 tests and retained its separate 260 cases, 8,926 readings and 55 open priority targets per preparation. Neither register has been replaced.

## A prediction beyond orbital decay

For B1913 the stored law transmits 0.99988635 of the prompt power and 0.99992837 of the prompt angular momentum flux. For J1757 the fractions are 0.99985629 and 0.99990951. Applying the power fraction to both losses misses a change in eccentricity. The independent orbital integration resolves it. These are intrinsic derivatives in s⁻¹ at the stated inputs.

| Binary | Prompt / leading GR | Stored | Scaling both losses by the power fraction |
|---|---:|---:|---:|
| B1913+16 | −1.8058481 × 10⁻¹⁷ | −1.8055977 × 10⁻¹⁷ | −1.8056429 × 10⁻¹⁷ |
| J1757−1854 | −7.1162542 × 10⁻¹⁷ | −7.1149937 × 10⁻¹⁷ | −7.1152315 × 10⁻¹⁷ |

The [B1913 data](https://arxiv.org/abs/1606.02744) constrain an apparent eccentricity change. The [J1757 timing study](https://academic.oup.com/mnras/article/553/1/stag1861/8845836) treats its detection as a future goal. Spin and aberration affect the radio observable. The change between these two models also occurs at an order where other corrections to leading quadrupole emission matter. These are predictions within the specified approximations. No timing detection or new parity credit follows.

## Can one rule also propagate the field?

The [weak normalization test](derivation.md#what-the-static-test-can-fix) couples the stationary clock and ruler to the reaction force within a restricted retarded tensor theory. The same normalization gives the inverse-square limit and the coefficient 2/5 in the recoil. The [finite neighbour study](propagation.md) tests which direction sets can carry this propagator and its force. The [material release experiment](source/README.md) now returns the force of a conserved source to one moving internal mode. It exposes a discrepancy that the transverse projection hid. The binary integration here used the analytic weak limit. A rotating finite source remains open.

The shortest cubic offsets cannot meet both the angular and spatial conditions with one set of nonnegative weights. Adding a second axial step allows both. The face rule assigns total weights 2/15, 4/5 and 1/15 to the six axial, twelve face-diagonal and six double-axial neighbours. A [driven conserved stress](emission.json) on this grid showed a common energy bias across the two tensor sectors. Accounting for both the mode density and the finite source derivative [fixes a numerical step](step.md) without a fit. The [two reserved pulses](verification.md) also improved. Directional errors, the finite propagation cone and the unknown physical spacing remain separate questions.

The [independent time-domain calculation](confirmation.json) recovered the normalized energies to within 1.28 × 10⁻⁸. The final inverse-square force error on the face grid at 384 cells was 5.57 × 10⁻⁸ or less. The maximum pulse field error increased from 0.001692 to 0.001711 while the scaled peak pulse force error dropped from 0.04162 to 0.02335. A small numerical response before the continuum arrival persists. Keep both time steps as controls for propagation. [All signed checks and limits](runs.md#independent-field-check)
