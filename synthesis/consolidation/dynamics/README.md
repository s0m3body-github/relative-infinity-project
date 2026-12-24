# Which changes can a clock see inside a moving star?

22 December 2026 · [Derivation and assumptions](derivation.md) · [Material calibration](material.md) · [Joint comparison](results.json) · [Receipts and next study](runs.md)

**A clock can slow down without requiring a second independently moving energy store.** Under the [stationary assumptions](../derivation.md), the quantity governing the clock can impose an energy constraint. The physical degrees of freedom in this test are moving layers of matter. One layer changes the energy inside it by doing pressure work on its neighbours. We require every local observer to infer the same enclosed mass from the changing area and the radial distance between layers. That additional assumption selects one of three candidate motion laws.

This provides a limited answer to the negative gradient term in the stationary calculation. With the relativistic local boost, spherical geometry, perfect-fluid work and clock transport assumed, the resulting dynamics recovers [Misner and Sharp's spherical fluid equations](https://doi.org/10.1103/PhysRev.136.B571). These equations were known in advance. The calculation supplies neither a microscopic origin for the boost nor a general stability proof. The active numerical test concerns linear radial motion about a stationary star.

## Same mass, opposite responses

[Mode comparison](stability.json) · [Nonlinear energy test](shell.py) · [Conventional pulsation equation](https://arxiv.org/pdf/gr-qc/0011093#page=2)

For the original contact strength 1, two stationary configurations have the same pulsar mass of 1.4378 Suns. One has a radius of 13.08 km. A small radial disturbance oscillates at about 866 Hz in its fundamental mode. The other has a radius of 10.95 km. Its lowest squared frequency is negative and it is unstable. This material also has a separate heavy-star problem. The frequencies are calculations for these idealized interiors.

The two meshes and the separate conventional solver agree on the signs for all 21 saved configurations. Eighteen are radially stable and three unstable. All three kinetic prescriptions give that same classification. Only the common-boost prescription agrees with all four reference squared frequencies within 0.0016% in the comparison of the two finer meshes. At contact strength 4 and the central mass, it predicts 646 Hz, against 696 and 599 Hz for the alternatives. The finite work calculation independently recovers the first and second mass variations. These results concern a constrained energy. Stability of radial perturbations does not establish stability against every type of disturbance.

## A sign change caused by the signal path

[Wave packets](pulse.json) · [Direct paired ticks and return path](ray.json)

Start a small disturbance in the inner quarter of the star. Send two test signals from halfway out to a receiver at 80% of the radius. At the largest reference period response, compare the reduced-inertia prescription with the common-boost rule. For the stable strength-1 example the local endpoint calculation predicts a **positive** difference of +0.08565. Timing both rays through the moving material gives **−0.27948**. Retransmitting immediately and timing both returns at the original clock gives **−0.64027**. The numbers are dimensionless linear slopes per normalized perturbation, with the sign defined as alternative minus common boost. A positive change means a longer normalized received interval.

The direct calculation uses a normal-mode solution of the same chain, two perturbation amplitudes and two tick spacings. Its one-way prediction agrees in sign with the time-stepped value −0.27960. The direct paired-difference screen resolves 27 of 28 one-way comparisons and 28 of 28 return comparisons per alternative. The initial more conservative one-way screen resolves 24 and 23. These are numerical screens for ideal transparent signals. No real clock inside a pulsar has made this measurement.

Across 84 propagation cases, the largest normalized error in energy, transfer through the middle boundary or radial impulse balance was below 2.1 × 10⁻¹¹. Reversing all layer velocities returned the state within 10⁻¹¹ in the specified norm. Reversing only the launch region left a discrepancy of at least 0.30. The current state of the neighbouring material retains what a local reversal misses.

## A harder test with actual pulsars

[First two pulsars](radius.json) · [Third pulsar and GW170817](transfer.json) · [Measured intervals and conventional inputs](material.md)

The same equilibrium equations can still give very poor predictions if the material assumption is wrong. None of the 24 constant contact strengths met the joint radius screen. Two of 224 models with a change in compressibility did. We froze both choices before transferring them to the last two observations.

| Fixed choice | J0437 radius | J0740 radius | J0614 radius | GW170817 effective tidal deformability |
|---|---:|---:|---:|---:|
| Earlier transition, sound speed squared 0.75 | 12.232 km | 12.413 km | 12.353 km | 377.6–392.1 |
| Later transition, sound speed squared 1 | 12.231 km | 11.824 km | 12.339 km | 292.6–313.3 |

The earlier transition alone survives every tested mass offset on the first two pulsars. The later one depends on the spin correction for J0740. Both pass both [GW170817 low-spin intervals](https://arxiv.org/pdf/1805.11579#page=8) for all 27 sampled mass choices when the standard tidal response is used. At J0614, both land inside the [NICER-only 9.88–12.77 km interval](https://arxiv.org/abs/2609.00965) and exceed the [9.43–11.30 km interval](https://arxiv.org/abs/2506.14883) by more than 1 km. Neither passes the full transfer screen. A central 68% interval is a demanding consistency check. Missing one does not falsify a material model. Both gravity implementations inherit the discrepancy.

## Two effects from one stellar interior

[Rotation and timing](spin.json) · [Angular work and numerical checks](runs.md#rotation) · [Final audit](audit.json)

The Double Pulsar comparison previously supplied a trial radius and a shape for the density distribution. The new calculation uses the two previously selected materials to determine both. With the alternating orbital law, the nominal inferred moment of inertia of pulsar A is respectively 1.311 and 1.218 in units of 10³⁸ kg m². The same inertia changes the orbital advance through rotational dragging and the orbital period through spin loss.

Both choices meet the primary joint timing screen for every one of the 129 calibration settings, including the independent radiation sensitivity. All five orbital prescriptions have primary examples throughout these settings. None of the 129 survives the extra iterative spin criterion for either material with the alternating or reference advance. The nominal iterative discrepancy is about −2.45 quoted errors. The two eclipse analyses share observations. The change removes an independently adjustable stellar profile for this calculation. It leaves the leading spin coupling, radiation normalization, higher-order orbital law and instrument assumptions as separate inputs. [Measurement decisions](../../relativity/double/evidence.md#spin-measurements-and-the-eclipse-conflict)

The next consolidation test is to derive the angular shear and moving quadrupole response from the same constrained local work. In parallel, examine the joint mass and radius likelihood, background model and viewing geometry for J0614 before revising the gravitational rule. Preserve both receiver reductions and the seven sensitivity controls.

## Parity remains open

No case in the [frozen parity register](../README.md#how-close-is-grsr-parity) changes. The 49 direct cases and 12 reviewed replacements have yet to pass under one common model. The registered Sgr A* shadow and the Brown calibration of J0651 remain open. The cold white dwarf in J0337 still misses the spectroscopic gravity by about 25 quoted errors. This work reuses the earlier reference controls and changes no simulator law.
