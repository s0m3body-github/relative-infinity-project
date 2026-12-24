# Can the released body rotate without an external torque?

The [surface experiment](flux/README.md) now measures the rotation stored in the field and the amount transported across each enclosing surface. The [body-diagonal counterexample](flux/README.md#why-the-body-diagonal-matters) separates conservation of the paired phase charge from physical rotation of the source.

23 December 2026 · [Derivation](derivation.md) · [Frozen tests](protocol.md) · [Runs and collection](runs.md) · [GR/SR status](../../../status.md)

**The tilted deformation can start turning on the first update, before a wave has travelled.** The effective inertia matrix accounts for the first signed reading in every direct release. Across 336 comparisons, exchanging the two static response terms between boxes accounts for the change in motion over four periods. Rotation can persist or increase in a larger box. A separate apparent loss comes from how field amplitudes are paired when counting angular momentum.

The [previous release](../README.md#releasing-the-body) used one oscillating shape. Here the body can deform in two perpendicular quadrupole patterns. A transverse kick starts the pattern turning. Its opposite tests the sign. Initially both coordinates are held and their stationary field is already present. The body then interacts only with its field. The spring, initial impulse, spatial profile, common coupling to stress, and linear field dynamics are assumptions. This is a mathematical test before transferring the mechanism to an orbit.

## What rotates?

The direct mechanical reading is the signed area rate q ∧ v / Ω of the two deformation coordinates. A positive kick supplies one unit of total rotation in this normalization. A second reading includes the field and the kinetic cross terms. It depends on which field amplitudes represent a rotation of one another. All results below use the original clock and smaller inertia M = 2 × 10⁷ unless specified. Each run covers four periods. The box is at rest, its side is one and G = c = 1 except where the volume is varied.

The [first comparison](results.json) used 508 combinations of spatial and temporal settings shared by both inertias and seven preparations. The peak normalized energy error was 3.32 × 10⁻¹¹. The largest error in the signed torque balance was 1.50 × 10⁻¹³. Reversal about a principal tensor was exact in the output. The original single-sector energies agree to 6.34 × 10⁻¹². All 16 previous point failures remain. There are 26 excluded two-coordinate settings including new orientations and placements, all at zero radius. No extended setting failed the stability criterion.

For a physical bearing π/8 away from a principal tensor, no kick, and radius 1/16, the peak magnitude of mechanical rotation was as follows.

| Cells per side | Profile and transfer | Normal | Peak from rest |
|---:|---|---|---:|
| 32 | Product, two samples | [001] | 6.2862 × 10⁻⁴ |
| 32 | Product, two samples | [111] | 0 |
| 384 | Product, two samples | [110] | 4.9976 × 10⁻⁶ |
| 512 | Product, two samples | [001] | 6.8799 × 10⁻⁶ |
| 512 | Sphere, two samples | [001] | 7.6250 × 10⁻⁷ |
| 512 | Sphere, four samples | [001] | 9.0673 × 10⁻⁷ |
| 512 | Sphere, four samples | [111] | 0 |

Only the [body diagonals](derivation.md#which-planes-are-degenerate) make the two eigenvalues equal for **every** cubic group in the common-centre experiment. In those directions the maximum change in total paired charge was 2.45 × 10⁻¹⁵. This special symmetry cannot justify orienting every source along [111].

## Repeating the measurement with all ten field components

The [direct propagation](local.md) advances the mass, three momentum and six stress waves in position space. It tests a fourth direction [123], keeps the off-diagonal inertia and applies the adjoint return at the same sites. The [full reduction](local_results.json) passed four tests and retained all 336 runs. The [comparison](comparison.json) found a maximum displacement error of 5.45 × 10⁻¹⁵ or less across the 288 centred runs and 12 old axial controls. All 36 deliberately displaced oblique controls missed the common-centre prediction. Their errors ranged from 3.95 × 10⁻⁴ to 3.50 × 10⁻³, even though both continuity residuals stayed below 2.61 × 10⁻¹⁵.

These [individual readings](runs.md#direct-readings) use the product profile with half-width 1/16, a tilted hold and no kick. Compare the signed value at the largest magnitude.

| Cells | Normal | Stress placement | Mechanical rotation | Peak displacement error against the common-centre formula |
|---:|---|---|---:|---:|
| 32 | [111] | Two samples | +1.42 × 10⁻¹⁸ | 1.11 × 10⁻¹⁶ |
| 32 | [123] | Two samples | +4.0042 × 10⁻⁴ | 7.77 × 10⁻¹⁶ |
| 64 | [123] | Two samples | +9.6751 × 10⁻⁶ | 7.77 × 10⁻¹⁶ |
| 32 | [123] | Unshifted samples on offset sites | −1.9880 × 10⁻⁴ | 8.81 × 10⁻⁴ |

The last run satisfies both field continuity equations within 1.86 × 10⁻¹⁵ yet reverses the signed peak. A single shear amplitude can lose its Fourier phase in the power. Two interfering tensor patterns expose the misplaced stress.

## What sets the first reading?

In the tilted basis the held displacement is (1,0). At release the displacement change, velocity and perturbation field all vanish. With no kick the initial acceleration solves M_eff q̈ = −MΩ²(1,0), where M_eff is the effective two-coordinate inertia including the static calibration and instantaneous contact term. The first normalized mechanical rotation is therefore

    J₁/₂ = δ M Ω (M_eff)₂₁ / det(M_eff).

The restoring force points along the original deformation. When the inertia couples the two coordinates, the acceleration has a transverse component. The [first-step check](first_results.json) used the recorded first readings and inertia matrices from all 112 direct releases without a kick. The closed form and the numerical update agree within 5.43 × 10⁻²⁰. All 84 releases about [001], [110] or [123] exceeded 10⁻¹⁰ in magnitude. The 28 about [111] stayed below 2.49 × 10⁻¹⁹. In 59 of the 84, the largest rotation during the run had the opposite sign from the first reading. This check locates the start of the motion within the assumed equations. It does not predict the entire time history from the inertia alone.

## A false loss of field rotation

On the 512-cell mesh with a spherical radius of 1/16, [001] and four-site transfer, the two mechanical loss rates are 0.0252474022 and 0.0252473714 per crossing. The weak sinusoidal reference is 0.0251635216. The positive launch with the original pairing still loses 4.8034 × 10⁻⁵ of the total rotation charge. Distinguish this end change from both the numerical balance error and mechanical damping.

In a [separate exact-dispersion comparison](pairing_results.json), the grid of 121 settings keeps each motion fixed and changes how the field charge is read. Frequencies extend to 128 cycles per unit length in this table. The step is the same as the 512-cell clock. The source is again a sphere of radius 1/16. The two readings pair directions within each sign and permutation group, or across the complete set of equal frequencies.

| Spatial domain | End change for positive launch within groups | Peak change across equal frequencies | Peak mechanical rotation from rest |
|---|---:|---:|---:|
| Periodic side 1 | −4.7954 × 10⁻⁵ | 1.0893 × 10⁻⁵ | 9.1073 × 10⁻⁷ |
| Periodic side 2 | −4.7881 × 10⁻⁵ | 5.5479 × 10⁻⁶ | 1.1379 × 10⁻⁷ |
| Periodic side 3 | −4.7874 × 10⁻⁵ | 3.6942 × 10⁻⁶ | 3.3712 × 10⁻⁸ |
| Periodic side 4 | −4.7872 × 10⁻⁵ | 2.8074 × 10⁻⁶ | 1.4222 × 10⁻⁸ |
| Unbounded, radial integration | −4.7871 × 10⁻⁵ | 6.66 × 10⁻¹⁶ | 0 |

Both angular quadratures give 0.398355164856 for the mixed weight of the group pairing and 0.4 for rotation of the full spherical pattern. [The inequality](derivation.md#a-test-of-the-field-generator) is strict even in the isotropic continuum. In the full comparison the motion and energy were identical between readings. For the unbounded controls the maximum charge error under spatial rotation was 5.56 × 10⁻¹⁵. The finer radial pitch, cutoff 384 and clock resolution 2048 still give −4.7959 × 10⁻⁵ for the original pairing. The definition of field rotation is therefore enough to produce an apparent loss of this size.

The original lattice has unequal frequencies in directions that share a continuum radius. The control cannot establish conservation of physical spatial angular momentum on that lattice. Keep the earlier charge and its discrepancy. A usable finite rule needs the spatial moment of the exchanged force and its flux, including the boundary or an explicit material recipient of the torque.

## Separating the effect of the boundary

The [volume study](boundary.md) keeps pitch, step, profile, launch and material constants fixed. It changes the periodic side from 1 to 2, 3, 4 or 8 where the grid permits. For [001] the return splits into an acceleration term B, a restoring term D and a travelling field. Each box supplies its own static coefficients before release. In diagnostic copies, exchange those coefficients between boxes while retaining the original propagating field. Compare each history against a full calculation in the target box.

The [336 paired comparisons](boundary_results.json) cover both inertias, both widths and both profiles. The table gives the [largest errors](comparison.json) over time, all seven preparations and all comparisons. The right column counts comparisons above 10⁻¹⁰ in mechanical rotation.

| Static coefficients taken from the target box | Peak displacement difference | Peak mechanical rotation difference | Above tolerance |
|---|---:|---:|---:|
| Neither | 5.838 × 10⁻⁶ | 2.795 × 10⁻⁶ | 336 |
| Inertia term B alone | 1.828 × 10⁻⁸ | 1.779 × 10⁻⁸ | 184 |
| Stiffness term D alone | 5.825 × 10⁻⁶ | 2.778 × 10⁻⁶ | 336 |
| Both from the small box, large-box field | 1.388 × 10⁻¹⁵ | 1.776 × 10⁻¹⁵ | 0 |
| Both from the large box, small-box field | 1.443 × 10⁻¹⁵ | 1.665 × 10⁻¹⁵ | 0 |

Within each comparison B alone left 0.60–0.72% of the original peak rotation difference. D alone left 99.29–99.41%. The maximum normalized difference in the travelling kernels was 4.25 × 10⁻¹⁷. The native solutions also matched the earlier acceleration recurrence to within 2.97 × 10⁻¹⁴. During this interval the box dependence is explained by static calibration. Waves can still exchange energy and angular momentum with the body in both boxes.

**Increasing the box size does not reliably reduce rotation from rest.** Among the 168 spherical comparisons the absolute peak grew in 164, fell in four and changed sign at its peak in 14. For the product profile the magnitude grew in 68 and fell in 100. These settings share controls and have no statistical interpretation as independent measurements.

For example, hold a sphere of radius 1/16 at π/8 to a principal tensor, use the four-site transfer and change the side from 1 to 2. Signed values are evaluated at each history’s own largest magnitude. The difference column uses the maximum of the same-time difference over all seven launches.

| Cells per unit length | Side 1 peak from rest | Side 2 peak from rest | Peak rotation difference |
|---:|---:|---:|---:|
| 64 | −2.2034 × 10⁻⁵ | −2.2971 × 10⁻⁵ | 9.3701 × 10⁻⁷ |
| 128 | +1.9751 × 10⁻⁷ | −9.8123 × 10⁻⁷ | 8.2476 × 10⁻⁷ |
| 192 | +7.2165 × 10⁻⁷ | −9.3759 × 10⁻⁸ | 8.1541 × 10⁻⁷ |
| 256 | +8.5217 × 10⁻⁷ | +4.9818 × 10⁻⁸ | 8.0236 × 10⁻⁷ |

The small signed peak at 128 cells in the unit box would give a misleading impression of convergence. The remaining rotation can depend on finite pitch, stress placement and source shape. No calibration has been chosen from the measured peak.

## Implication for the binary comparison

Retain the prompt model and the earlier stored discrepancies. The [link current](flux/derivation.md) counts the angular momentum carried across two surfaces and identifies a torque term that needs a physical recipient. Test the same independently specified material calibration at several pitches and volumes. The rotating material has a fixed centre and no self-gravitating orbital solution. No binary forecast or observation has changed.

The [simulator replay](regression.json) passed 980 tests. Each preparation retains 261 cases, 9,284 readings, 165 whole-case reference passes and 52 open entries in the original register. The result sections agree with the [preceding full replay](../laboratory/response/crossing/flight_regression.json). The [selected GR/SR comparison](../../../status.md) has narrower scope.
