# Which part of the torque comes from calibrating in a box?

23 December 2026 · [Calibration protocol](protocol.md) · [Release equation](motion.md) · [Scheduled runs and collection](runs.md) · [Two-surface account](../README.md)

**For the finely resolved sphere released from rest, changing the mechanical calibration reverses the signed peak. Removing the copies of the source after that has very little effect.** A residual remains even with an isolated source. The tilted kicks still require angular impulse, and the cubic product profile gives a larger residual from rest.

The comparison uses the [same two-coordinate deformation](../../derivation.md) at a stationary centre. A change to the mechanical subtraction changes the motion. It must be specified independently of the measured torque. For each fixed pitch and material the isolated calibration comes from the same spatial links extended to an infinite lattice. The periodic held field still acts on the material in every finite volume. During the release, a separate pulse calculation checks what can return to the source within four periods.

## Full comparison

The [89-job reduction](release.json) returned 704 settings with no flags. It recovered 576 earlier unit-box readings and 336 enlarged-box comparisons. The largest reference discrepancies in cumulative torque and mechanical rotation were 2.58 × 10⁻¹⁶ and 2.42 × 10⁻¹⁵ respectively. Across all histories the largest changes in angular impulse from the mechanical calibration, travelling images and static images were 2.622 × 10⁻⁶, 4.511 × 10⁻¹⁷ and 4.020 × 10⁻¹². Each number is a separate maximum.

The isolated calibration does **not** generally reduce the rest discrepancy. At the geometry clock and lower inertia, with four-site spherical stress and corrected four-site rotation, six isolated rest peaks were smaller than the native unit-box peaks, 36 were larger and 14 agreed within 10⁻¹⁰. The forward counts were 42, 3 and 11. The reverse counts were 27, 18 and 11. The half-step clock gives −8.690 × 10⁻⁸ from rest and +6.090 × 10⁻⁷ forward for the 256-cell sphere in the example below. The [actuator test](drive/README.md) asks whether any directional effect is left when field rotation is excluded from the instrument.

## Signed results from individual jobs

The following readings use [001], the geometry clock, M = 2 × 10⁷, radius 1/16, four-site stress and component interpolation and the corrected orbital measurement. The initial physical angle is π/8. Each entry is the cumulative extra angular impulse, in units of MΩ for the tensor coordinates, at its largest absolute value. A positive kick supplies +1. These individual [trial records](runs.md#collection) are included in the comparison.

| Profile and n | Rest, native unit box | Rest, unit box with fixed calibration | Rest, isolated | Forward, isolated | Reverse, isolated |
|---|---:|---:|---:|---:|---:|
| Sphere 128 | −6.622 × 10⁻⁷ | −1.502 × 10⁻⁶ | −1.502 × 10⁻⁶ | +9.830 × 10⁻⁶ | −9.347 × 10⁻⁶ |
| Sphere 192 | +7.298 × 10⁻⁷ | −2.824 × 10⁻⁷ | −2.824 × 10⁻⁷ | +1.926 × 10⁻⁶ | −1.833 × 10⁻⁶ |
| Sphere 256 | +8.570 × 10⁻⁷ | −8.777 × 10⁻⁸ | −8.777 × 10⁻⁸ | +6.081 × 10⁻⁷ | −5.791 × 10⁻⁷ |
| Product 256 | +7.328 × 10⁻⁶ | +6.410 × 10⁻⁶ | +6.410 × 10⁻⁶ | +1.636 × 10⁻⁶ | +1.513 × 10⁻⁶ |

The native unit box happens to give a smaller peak magnitude at 128 cells. The ordering changes at the two higher resolutions. For the 256-cell sphere even the **native doubled box** gives +5.595 × 10⁻⁸ from rest, with opposite sign to the isolated reading. An apparently small residual in one box can hide two competing effects. Successive signed peaks can occur at different ticks. Their subtraction does not give the maximum difference between histories.

In that sphere's unit box, changing the calibration alone changes the cumulative angular impulse by up to 9.1853 × 10⁻⁷ over the seven preparations and four instruments. There is no resolved change on then removing the returning waves. Removing the remaining periodic held field changes it by at most 4.27 × 10⁻¹⁴. The product control in job `20158e604fe042038791556913c0ca0e` is fixed in the laboratory. Its spatial profile breaks continuous rotational symmetry even in isolation. Reversing a kick about a tilted initial pattern need not reverse its entire torque.

## Independent static check

The [58-job study](static.json) covers 224 source configurations. Let Λ be the positive dimensionless symbol of the 62-link operator. The two real kernels at separation d average cos(k·d)/Λ and [cos(k·d) − 1]/Λ². The subtraction is legal because the two density columns A each sum to zero. This removes the divergent constant before integration. The [calculation](green.py) contracts these kernels with the exact compact density, momentum and rotated source correlations. In the notation of the [field balance](../derivation.md), with H₁ and H₂ acting by convolution, the subtraction matrices are

    C₀ = π n Aᵀ H₁ A
    C₁ = (π/n) Aᵀ H₂ A − 4π n Bᵀ H₁ B − (2π/L³) I.

Here B means the two momentum patterns div S. The final term removes the spatially uniform stress mode in a finite box and vanishes in isolation. The effective coefficient called B in the [force equation](motion.md) adds the local stress contact to C₁ and takes its two principal values.

The largest errors in the two lattice Green identities were 1.211 × 10⁻¹⁴ and 8.574 × 10⁻¹⁵. Two quadrature orders differed by at most 3.930 × 10⁻¹⁷ in the normalized coefficients. All 112 overlapping volume changes reproduced the earlier inertia and stiffness differences within 1.274 × 10⁻¹⁷ and 2.102 × 10⁻¹⁵ respectively. The static tests also compared the held scalar torque with the full periodic Fourier calculation. These are internal checks at the tested resolutions.

## Scope

The calculation still imposes a centre, envelope and launch. It supplies no recipient for the remaining torque or derivation of an orbiting binary. Retain the [earlier discrepancies and GR/SR assessment](../../../../../status.md). The registered predictions and both measurement preparations are unchanged.
