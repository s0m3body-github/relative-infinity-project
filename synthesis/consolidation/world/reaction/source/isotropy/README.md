# Can positive local links suppress the effect of orientation?

24 December 2026 · [Source and detector](../README.md) · [Scheduled runs](runs.md) · [Frozen work and release tests](comparison.md)

**[Reversing the kick exposes a second discrepancy](angular.md)** The wide sphere barely turns from rest, yet opposite kicks require about ±2.99 × 10⁻⁷ of additional angular impulse on the earlier instrument. A [two-clock lower bound](onset.md) exceeds 10⁻¹⁰ on 541 of 696 inputs. It leaves the two main fine-grid spheres unresolved. The [extended measurement](angular.md#twelve-instruments-on-the-same-motion) reduces the wide discrepancy to ±2.31 × 10⁻⁹ without changing the motion.

**[Which subtraction sets the rotation from rest?](findings.md)** Installing isolated coefficients in the original periodic box reduced the mechanical rotation below half its native magnitude in all 12 selected comparisons. Most of the change in the finely resolved sphere comes from the effective inertia. The common rate discrepancy persists.

**The new rule reduces the work difference on all eight selected drives. The first free releases still turn.** A local rule with 574 positive propagation bonds removes both identified fourth-order contributions to the relative work difference for a smooth sphere with sufficiently accurate stress placement. The shorter quadratic family cannot do this under the same angular and positivity constraints. The free motion reveals a cost even at the same tick and pitch.

## What led to the change

The [earlier drive](../rotation/flux/isolated/drive/README.md) applies two versions of the same deformation at different bearings. The instrument measures the external force over the commanded motion. At 512 cells all 16 predicted signs for the six- and eight-site placements were negative as forecast. All 1,128 common readings were reproduced. The size of the discrepancy was less predictable. In one six-site case the result was only about 56.4% of the leading estimate. There were 208 sign changes under doubling across the broader grid.

Increasing the accuracy of the signed placement leaves a smaller difference from how the model takes derivatives and how the wave travels. These are separate effects in the [work expansion](../rotation/flux/isolated/drive/leading.md). We chose the new coefficients by local geometry alone. The older two-site positive placement and the signed four-site control retain their own orientation errors.

## Physical assumptions and mathematical limits

Use the lattice rest frame, G = c = 1, spatial pitch h and computational tick σh. A site and its staggered neighbours carry the linear metric components and the density, momentum and stress of a small planar deformation. Each directional difference uses a local filter on the same spatial axes. Apply the same difference in the two continuity relations, the adjoint to return work to matter and the adjoint square to propagate the field. The spring, two inertias, held state, gravitational coupling and initial lack of incoming waves remain supplied. The extended filter is an additional physical assumption. A positive propagation coefficient does not imply positive interpolated stress or positive energy for every coupled preparation.

Write pᵢ = 4 sin²(kᵢh/2). The spatial symbol h²λ is Σ pᵢ Sᵢ². The [filter constraints](protocol.md) keep the original angular fourth moment, link normalization and relation σ² = 40b/3. In the full condition, each squared gradient divided by its continuum counterpart has the same correction in every direction through relative order (kh)⁴. The weaker condition cancels the two spherical averages at this order. It allows distinct rays to disagree. Neither condition constrains all higher moments, prescribed nonspherical inputs or the motion of the lattice itself.

### Why the quadratic filter failed

The [sampled search](survey_results.json) found no nonnegative choice in 10,749,636 real roots. Its original tests miscounted axis permutations. The [exact domain](exclusion.md) follows from the second moments and corner wave vectors. It contains even the weaker branch with arbitrary filter signs. Every bond and the fourth angular residual is a quadratic form in (1,b,d,Y). A strictly negative bond throughout a box or a strictly signed angular residual excludes that box.

1. The [integer interval calculation](cover_results.json) visited 34,136 boxes through depth eight and left none undecided. The result retains a failed corner test. A negative power of integer −1 in that test produced floating-point arithmetic. The corrected test uses parity of the exponent.
2. The [second calculation](audit_results.json) checked the original matrices against the reconstructed coefficients and passed all seven corrected tests. For any point u in a box, uᵀMu is a convex combination of vᵀMw over pairs of vertices v,w. Evaluating these pairs with integers covered the entire domain in 25,401 visits through depth ten. There were no unresolved boxes. Both methods share the polynomial model.

This excludes the specified quadratic family, including boundary values and zero bonds. It leaves other angular conditions, factorisations and local material rules open.

### What changes with cubic terms

Cubic powers of pᵢ enter at a higher order while changing the short bonds. The [numerical search](extended_results.json) cleared 61 of 64 cubic and 64 of 64 quartic starts. A start need not give a distinct solution. The [exact check](witness.md) tested all 64 cubic inputs, including the near misses. It retained 63. Keep the failed lower bound −1.81236 × 10⁻¹² at displacement (1,1,0) for `3-full-3-2`. Quartic results remain exploratory.

| [Verified quantity](witness_results.json) | Full `3-full-2-0` | Average `3-mean-2-0` |
|---|---:|---:|
| Off-centre bonds | 574 | 574 |
| Lower bound on each bond | 9.3548 × 10⁻⁸ | 1.4596 × 10⁻⁷ |
| Lower bound on Sᵢ | 0.25065 | 0.22893 |
| Squared tick σ², rounded | 2.027369 | 2.033996 |
| Upper bound on h²λ | 1.545565 | 1.716537 |
| Upper bound on σ²h²λ | 3.133430 | 3.491429 |
| Sixth spatial residuals, rounded | 0, 0 | −0.582518, +0.582518 |
| Sixth directional residuals, rounded | −0.002517, +0.002517 | −0.018129, +0.018129 |

The fourth angular equation holds at a unique root within each supplied bracket. Its residual near 10⁻³⁴ in the archive is for the rational midpoint. The floating-point experiments use a rounded midpoint. Bernstein bounds cover the continuous frequency cube, including edges and corners. The gradient factors stay positive, so there is no extra zero mode. The wave bound is strictly below four on the geometry clock. The propagation stencil extends to Manhattan distance seven, with a larger domain of dependence per tick than the original 62 links. This is a cost of the construction. No minimum number of links has been established.

The [matched studies](runs.md#collect-first) compare work at common pitch, step, source and volume. They also test the coupled stability limits, signed rotation from rest and loss over four cycles. The paired phase charge used there need not equal spatial angular momentum. A physical recipient of torque, the full response of a moving binary and experimental selection of a common rule remain open.

## Work and release at 512 cells

The [completed drive comparison](drive_results.json) reports no flags and no misses on the eight predictions. The old periodic reproduction error was at most 4.24 × 10⁻¹⁵. The [selected trial packets](runs.md#first-512-cell-readings) compare the same spherical source in a unit periodic cube, with eight-site signed stress, about [001]. Each entry is the first work minus the second divided by their mean. The physical bearings differ by 45 degrees. The clock column uses the original geometry step for both rules. The half-step column uses h/2.

| Radius | Duration | Clock, old | Clock, full | Half-step, old | Half-step, full |
|---|---|---:|---:|---:|---:|
| 1/16 | 1/8 | −1.06706 × 10⁻⁷ | −3.70958 × 10⁻¹⁰ | −1.06758 × 10⁻⁷ | −3.73983 × 10⁻¹⁰ |
| 1/16 | 1/16 | −1.40657 × 10⁻⁷ | −2.86325 × 10⁻⁹ | −1.40846 × 10⁻⁷ | −2.87745 × 10⁻⁹ |
| 1/32 | 1/8 | −4.06104 × 10⁻⁷ | +1.33367 × 10⁻⁸ | −4.07935 × 10⁻⁷ | +1.34003 × 10⁻⁸ |
| 1/32 | 1/16 | −1.64155 × 10⁻⁶ | +4.16588 × 10⁻⁸ | −1.64441 × 10⁻⁶ | +4.13854 × 10⁻⁸ |

Both individual readings also move. In the first row at the original step the old works in units MΩ² were 0.00044306664592 and 0.00044306669320. The new works were 0.00044306352301 and 0.00044306352317. The smaller split therefore cannot establish a more accurate absolute work. The weaker rule gives a smaller absolute split than the full condition for the wider sphere and a larger one for the narrower sphere. The full condition was selected before the trial.

**Two controls get worse.** At radius 1/16, duration 1/8 and the original tick, the eight-site product goes from −0.01117924 to −0.01120636. On the sphere with the positive two-site placement the result goes from +0.00200173 to +0.00200495. On the eight-site sphere the spike still gives +8.57397 × 10⁻⁷ with the full rule. At 256 cells per unit length, radius 1/32, eight sites and duration 1/8, doubling the box side changes the full rule's fractional work difference by +3.25 × 10⁻¹⁵. This volume check holds the wave rule fixed.

On release use the original geometry step, the lower inertia and each operator's native periodic mechanical calibration. Read the signed peak mechanical angular momentum in units 2MΩ from tilted rest. For the positive principal impulse read the energy decay rate from the last two cycles, and keep the independent weak estimate.

| Radius | Rest, old | Rest, full | Rate, old | Rate, full | Weak estimate |
|---|---:|---:|---:|---:|---:|
| 1/16 | +9.10837 × 10⁻⁷ | +9.10685 × 10⁻⁷ | 0.02524739 | 0.02531563 | 0.02516352 |
| 1/32 | +9.02843 × 10⁻⁷ | +8.98698 × 10⁻⁷ | 0.05095373 | 0.05115648 | 0.05091029 |

The narrow sphere reverses its work difference while its free rotation stays positive. The rate moves farther from the weak estimate at both radii. The same trends survive h/2. The weak estimate assumes a sinusoidal source. The four-cycle release also contains the switching transient, feedback and frequency shift. The [completed release](free_results.json) and [calibration study](findings.md) distinguish inertia, stiffness and returning fields. Keep the 24 coarse-step exclusions and the original point-source control discrepancy.

## Empirical status

The [regression](regression.json) passed 980 tests. The ideal and stage-survival reports each match the corresponding [previous report](../rotation/regression.json), including 261 cases and 52 open targets across the wider register. This calculation changes no detector reading in the register. Retain the [individual comparisons](../../../../../relativity/individual/README.md) and [joint assumptions](../../../../README.md) separately. Full GR/SR parity remains unestablished.
