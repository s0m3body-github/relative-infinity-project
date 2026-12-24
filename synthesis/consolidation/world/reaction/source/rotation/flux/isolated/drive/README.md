# Does the direction of a deformation change the work?

24 December 2026 · [Protocol](protocol.md) · [Scheduled runs](runs.md) · [Isolated release](../README.md) · [GR/SR status](../../../../../../status.md)

**Yes, on the finite lattice tested here.** Turn the applied quadrupole by 45 degrees in the [001] plane, keeping the spherical envelope and displacement history fixed. The actuator has to supply different amounts of work. One can read this difference without assigning an angular momentum to the field. The short-pulse test gives an exact counterexample to rotational equivalence at every sampled sphere radius. With smooth drives the difference becomes much smaller as the spatial pitch decreases.

The [previous release](../README.md) included a nonzero deformation and its stationary field before the kick. Changing the calibration changed the observed rotation. Here start at zero, command the entire deformation and finish at zero. The force required to do this is the instrument reading. Use the same lattice in its rest frame and the same two principal quadrupoles. The drives are mathematical probes. No one has measured their forces in a laboratory.

## A contrast independent of the static calibration

Apply two pulses along the same tilted line in tensor coordinates. First use the same sign twice. Then reverse the second pulse. Terms from the mechanical spring and inertia cancel in the difference of the two applied angular impulses. So do the static subtractions. The second displacement can still interact with the field from the first. Its coefficient is fixed by the retarded return.

For example, take the wider sphere (radius 1/16), n = 64, four-site stress, geometry clock, lower inertia and duration 1/8. The [ten-field calculation](direct_results.json) gives the following normalized angular impulses. The initial physical tilt is π/8. In these coordinates the unit of angular impulse is MΩ.

| Installed material calibration | Same sign | Opposite sign | Difference |
|---|---:|---:|---:|
| Native unit box | +4.024922 × 10⁻⁷ | +5.225686 × 10⁻⁷ | −1.200764 × 10⁻⁷ |
| Isolated lattice in the same box | +5.373784 × 10⁻⁷ | +6.574548 × 10⁻⁷ | −1.200764 × 10⁻⁷ |

The separate principal drives require +0.0003856876 and +0.0003804739 in units of MΩ². In 308 [direct field trials](direct.md), the largest discrepancy between commanded work and final field energy was 5.471 × 10⁻¹⁶. The spectral angular contrast agreed to 2.067 × 10⁻¹⁶. Changing the static calibration moved a contrast by at most 2.140 × 10⁻¹⁶ in 32 controls. All reflected impulses and both changes to the field rotation instrument passed their checks.

For this fixed line each set of field components is driven by one spatial pattern times one time history. In unbounded space the pulse propagator is symmetric and commutes with the skew generator within each set. Its product with the generator is skew. The contraction with two copies of the same pattern therefore vanishes. The largest cumulative generator term at any sampled tick in the direct checks was 1.043 × 10⁻¹⁷. The integrated actuator torque is opposed by the source and static terms. The [earlier rotating launches](../../README.md) need not have this cancellation.

## A short pulse can distinguish the directions exactly

The [integer calculation](exact.py) uses the sphere profile proportional to (R² − |d|²)³ inside radius R in sites. Put uᵢ = pᵢ [1 − (α + 1/24)Σp + pᵢ/24]², pᵢ = 2 − 2 cos κᵢ and Λ = Σ uᵢ. With squared half-site transfers Fᵢ, cubic symmetry permits the following polynomial under the average over the squared form factor.

    V = (Λ² + 3u₁²)/4 − F₁ F₂ (Λ u₃ + u₁u₂)
    (P[1]₁ − P[1]₂)/(2π n⁵) = σ² mean(V)
    (P[2]₁ − P[2]₂)/(2π n⁵) = σ² mean((2 − σ²Λ)V)
    σ = nδ.

Integrate each power of p by taking the corresponding integer second differences of the profile autocorrelation. The two averages of V and ΛV are polynomials of degree at most four and six in α. Interpolate them with rational arithmetic and reduce by the [link equation](../../../../directions.py). Evaluate signs using a rational enclosure of the smaller root. This proof applies to the enumerated radii and the specified drive, with no numerical zero threshold.

The [exact signs](exact.json) cover 61 radii from 2 to 32 at half-site intervals, two placements and three steps. All 366 one-tick work differences are positive. All 366 two-tick angular contrasts are nonzero. On the geometry clock the contrast is negative at R = 2 for both placements and at R = 2.5 for the four-site placement. All other contrasts are positive. Fourier checks agreed within 8.76 × 10⁻¹⁶ in units of the larger one-tick return. The special [111] orientation remains degenerate.

## How much remains at fixed duration?

A single tick shortens as the pitch decreases. Instead prescribe a [smooth pulse](smooth.md) of duration 1/8. Divide the difference of principal works by their mean. The table gives that signed fraction for the wider sphere and the fixed cubic product at the same inverse width, using the geometry clock. The final column is the sphere's angular contrast for a **shorter** smooth pulse of duration 1/16.

| n | Sphere, two sites | Sphere, four sites | Product, four sites | Sphere, four sites, short angular contrast |
|---:|---:|---:|---:|---:|
| 128 | +0.031814 | +0.00089019 | −0.010502 | −3.4052 × 10⁻⁷ |
| 256 | +0.0079962 | +0.000056345 | −0.011128 | −2.0615 × 10⁻⁸ |
| 512 | +0.0020017 | +0.0000035305 | −0.011177 | −1.2760 × 10⁻⁹ |

At n = 512 the half-step sphere gives +0.0000035365 with four sites. For duration 1/8, the angular contrast at this pitch is below 10⁻¹⁰ on both clocks. Its sign at n = 64 changes between clocks. Keep those readings in the [archive](smooth_results.json). The original test compared an oblique floating-point calculation with exact zero and flagged the run. The [follow-up](leading_results.json) verified that only the test file changed, checked the exact [111] geometry separately, and found the maximum [111] residual across the archive to be 1.824 × 10⁻¹⁹.

The [low-frequency expansion](leading.md), derived after seeing the trend, gives a relative difference of +0.00200263 for two sites and +0.00000353474 for four at n = 512. The leading orders are two and four respectively. The dominant fourth-order term comes from how the stress is sampled between sites. The [next test](placement.md) removes that term by specifying two additional external profiles before examining their outputs. The remaining gradient and dispersion terms predict a small negative difference at the finest common settings.

A finite numerical mismatch need not survive the continuum limit. The cubic product retains a preferred orientation even in the continuous geometry. The work test establishes that a change to the angular readout alone cannot remove the directional response of the original finite system. A material recipient for the torque, motion of the centre and the transfer to a binary orbit remain open. No registered prediction or parity decision changed.

## What happened when the leading placement error was removed?

All **16 signs** in the [frozen forecast](placement.md) agree with the [new calculations](placement_results.json). These are correlated tests of an asymptotic prediction on the same equations. Neither an exact magnitude nor the sign at coarser resolution was required. The table shows the signed difference in work divided by the mean at n = 512 on the geometry clock.

| Radius | Duration | Six sites | Eight sites | Leading estimate for both |
|---|---|---:|---:|---:|
| 1/16 | 1/8 | −9.596 × 10⁻⁸ | −1.0671 × 10⁻⁷ | −1.0671 × 10⁻⁷ |
| 1/16 | 1/16 | −1.0221 × 10⁻⁷ | −1.4066 × 10⁻⁷ | −1.4060 × 10⁻⁷ |
| 1/32 | 1/8 | −3.628 × 10⁻⁷ | −4.061 × 10⁻⁷ | −4.163 × 10⁻⁷ |
| 1/32 | 1/16 | −9.670 × 10⁻⁷ | −1.6415 × 10⁻⁶ | −1.7074 × 10⁻⁶ |

For the narrow sphere and shorter drive the six-site response reaches only 56.4% of the leading estimate on the half-step clock. The eight-site response reaches 96.3%. At 256 cells the wider sphere with the short drive still gives a **positive** six-site difference, +2.691 × 10⁻⁷ on the geometry clock. The reduction records 208 sign changes under doubling across all profiles and preparations, including the spikes. Keep the distinction between convergence and cancellation at one pitch.

The [next geometry check](../../../../isotropy/protocol.md) tests whether the gradient and dispersion terms can be removed while retaining positive propagation bonds. These signed midpoint placements represent external drives. No change has been made to the original source or the clock.
