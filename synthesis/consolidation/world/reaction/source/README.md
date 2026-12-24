# A material source that feels its own retarded field

The [orientation study](isotropy/README.md) rules out the specified quadratic extension with nonnegative bonds. Its cubic alternative has 574 positive bonds and cancels two terms in the smooth spherical work difference. The [matched tests](isotropy/runs.md#collect-first) retain the 62-link result, the work on each bearing and seven free releases.

The [rotating source](rotation/README.md) now carries two independent planar deformations. It tests opposite angular impulses, releases from rest, all ten local field components and how the spatial domain affects the torque.

The [laboratory continuation](laboratory/README.md) tests the same spatial links against measured forces, a signed gravity gradient and rubidium phases. It distinguishes the effect of replacing an individual source by its centre from the effect of removing the measured source pattern or the detector spacing.

23 December 2026 · [Derivation](derivation.md) · [Frozen tests](protocol.md) · [Node runs and collection](runs.md) · [Previous binary result](../README.md)

**Use the same spatial differences to conserve matter and to propagate the field. Return the force by varying the same source.** This works for one small internal deformation of a finite body in the specified linear metric theory. Its displacement creates the density, momentum and stress waves. Those waves then change the next displacement. There is no prescribed waveform after release, extra radiation multiplier, internal delay or projection in the local update.

The [combined calculation](combined_results.json) uses one positive set of 62 links, a step determined by its geometry, and the same links for the receiver. A direct calculation from the retarded field and an independently reduced calculation agree within 4.89 × 10⁻¹⁵ in displacement on the small grids. The maximum fractional drift of the total discrete energy across the stable releases was 6.09 × 10⁻¹⁴. These are numerical consistency tests. The material profile, static mechanical calibration and form of the linear metric coupling are still supplied.

## The original discrepancy

The old program first extracted two transverse wave components. That produced a good outgoing power despite a mismatch in the local work the source would do. The [first comparison](link_results.json) reuses the physical pulses and the previous receiver convention. It reproduces the earlier projected energies to 3.40 × 10⁻⁹ or better. The first failing step is the equality between the squared material gradient and the wave operator. The original source can obey both continuity equations while that equality fails.

At 384 cells per side with the quarter-duration pulse, energies below are in units of the continuum energy of a unit trace-free quadrupole. A unit spherical perturbation should leave zero tensor radiation. The first three rows use the original geometry clock, the last uses the clock derived for its links.

| Spatial rule | Projected diagonal | Local diagonal | Local shear | Local spherical |
|---|---:|---:|---:|---:|
| Original centred | 1.00001222 | 1.01134664 | 1.01134587 | −0.01411216 |
| Staggered source with original propagation | 1.00001172 | 1.00001066 | 1.00001129 | +0.00000124 |
| First common square | 1.00000923 | 1.00000923 | 1.00000955 | 0 |
| Common square with angular condition | 1.00001390 | 1.00001390 | 1.00001445 | 0 |

Shortening the pulse to 1/8 gives −0.05557841 for the old spherical reading. Changing only the gradient leaves negative work for a longitudinal shear on the highest axial mode. On the final common rule, all 32 pulse calculations gave zero spherical work and the largest integrated projected versus local difference was 8.89 × 10⁻¹⁶. The [identity](derivation.md#which-difference-must-be-used-twice) explains this cancellation directly. It follows from the construction and supplies no independent evidence for the metric hypothesis.

## What the extra angular requirement costs

The first square missed the old fourth angular condition by 13/300. Requiring the actual spatial links also to average the source directions produces a [quadratic with two roots](directions.md). The larger has negative spatial weights. The smaller fixes the staggered filter at a ≈ 0.01936415 and b ≈ 0.06103082 and the integration step at Δt/h ≈ 0.90207773. Within the declared family, no free parameter remains for either choice. The pitch itself is a numerical input. This calculation supplies no universal physical cell size or time scale.

The [force experiment](instrument_results.json) exposed a separate instrument error. Averaging the first staggered gradient onto nodes gave a scaled peak force error of 0.0252274 for the pulse. Cubic interpolation gave 0.0247506. Taking the first displacement moment of the same links gave 0.0233317. All three kept exactly the same sampled wave values. The corresponding original centred force error was 0.0233481.

At 384 cells, each with its own geometry clock, both common rules have the following errors. Pulse energy uses the larger absolute departure across the two tensor sectors. Field and force errors use the original r and r² scaling, two directions and eight time samples.

| Reading | First common square | With angular condition |
|---|---:|---:|
| Pulse energy at duration 1/4 | 0.00000955 | 0.00001445 |
| Pulse energy at duration 1/8 | 0.00015518 | 0.00023575 |
| Pulse field | 0.00171002 | 0.00208672 |
| Pulse force | 0.02333166 | 0.02850560 |
| Pulse field at or before arrival | 8.08 × 10⁻⁹ | 1.38 × 10⁻⁸ |
| Final inverse-square force | 4.70 × 10⁻⁸ | 4.73 × 10⁻⁸ |

The additional angular requirement worsened all these finite-grid errors. Retain the first square as the accuracy control. The angular solution is useful when the same links must perform both jobs. The earlier finite mesh precursor and sixth-order directional differences persist. Neither rule provides exact continuum causality on a finite mesh.

## Releasing the body

The [material experiment](release.md) starts at rest with a unit displacement, a specified static field and no incoming perturbation. The spring frequency is 16π and its generalized inertia is 2 × 10⁷ or 2 × 10⁹ in box units. The two extended sources are products of compact cosine windows. For a common displacement they have different density patterns and radiation. The zero-frequency stiffness and inertia include the static field response. Remove those two terms once when computing the dynamic force. The normalization is fixed before the release.

In the [first release](release_results.json), the full-space polynomial return agreed with the modal method to 4.45 × 10⁻¹⁶. Disconnecting the return force left a fractional energy defect of at least 0.001489 in the small-grid controls. The [separate tensor update](tensor_results.json) reproduced the reduced trajectory to 7.17 × 10⁻¹⁵. In the final angular run the maximum relative field-divergence residual was 4.53 × 10⁻¹⁵. Omitting the momentum term, reading it one tick early, dropping the trace reversal or counting the conservative terms twice changed the returned force by at least 6.05 × 10⁻⁵ of the initial spring force at some tick in every direct trial.

For the smaller inertia, 384 cells and the geometry clock, the mechanical loss rate uses mean energies in the third and fourth free periods. The reference is the leading quadrupole rate with the prescribed spatial profile integrated independently. Rates are per box crossing.

| Material pattern | Weak reference | Released body | Signed relative difference |
|---|---:|---:|---:|
| Diagonal, half-width 1/32 | 0.04609074 | 0.04631003 | +0.476% |
| Shear, half-width 1/16 | 0.01665587 | 0.01673291 | +0.463% |

Across both orientations, both inertias and both extended profiles on that finest grid and clock, the signed differences ranged from +0.404% to +0.631%. The point reference for the smaller inertia is 0.06383802. The extended body can radiate much less. Replacing a measured size by one chosen to fit a decay would change the physical prediction.

**A point source of fixed calibrated inertia cannot survive arbitrary refinement in this model.** The required correction grows at least as (2π/3)(N³ − 1). The [finite-size bound](derivation.md#the-point-source-obstruction) removes this divergence at fixed positive width. The first study kept ten exclusions. The combined comparison tested 240 mechanical settings across three time steps. Sixteen point settings were excluded, twelve by nonpositive effective inertia and four by step instability. The larger inertia still gave point-source rate discrepancies of +9.31% and +13.15% at 384 cells on the geometry clock. The extended profiles passed the stability checks. No failed point case was used to set a width.

## What this establishes for GR and SR

The [registered replay](regression.json) passed all 976 tests. In each preparation it retained 260 cases, 8,926 readings, 164 reference-passing cases and 55 open priority targets. Both parity digests match the [previous register](../regression.json). The [separate selected binary and GR/SR comparison](../selection.json) remains attached to the earlier leading prompt and delayed implementations. Its 49 direct whole cases include the 13 reviewed replacements. Retain the 19 individual components, one conditional calibration and three shared whole-case misses separately. Preserve the central misses, the J0651 timing-selected example, its eleven adverse eclipses and the J2222 rounding record.

The original finite source has one internal mode and a stationary centre. It has no orbital angular momentum, and the imposed compact profile uses one shared displacement. A local material support law, self-gravitating binding and the nonlinear exterior remain open. No new observation has been credited, and the public preview is unchanged.

**Follow-up.** The [two-coordinate release](rotation/README.md) retains the original point exclusions and demonstrates a separate ambiguity in the count of field rotation. In the [volume experiment](rotation/README.md#separating-the-effect-of-the-boundary) static calibration accounts for the change between boxes, while mechanical rotation persists. A physical spatial flux of angular momentum on the finite links is still needed before the binary transfer. See the [current parity register](../../../../relativity/individual/README.md) and [newer whole-suite check](rotation/regression.json).
