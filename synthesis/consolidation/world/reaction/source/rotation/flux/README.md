# Where does the angular momentum go?

23 December 2026 · [Balance equations](derivation.md) · [Frozen tests](protocol.md) · [Node runs](runs.md) · [Earlier rotation tests](../README.md)

**The field carries a signed angular momentum across the enclosing links. A separate torque is still required.** In the simulated four-period release the mechanical rotation, its interaction with the field, the rotation stored in the field and the amount crossing the surface can all be measured independently of the earlier pairing of equal-frequency modes. The source and its static calibration generally have a nonzero torque in this accounting. The fixed lattice has no dynamical variable that receives the opposite torque.

The calculation uses the original linear, trace-reversed field, a finite two-coordinate deformation with fixed centre and a prescribed spatial envelope. Positions belong to the box frame and both time and length use the original box units with G = c = 1. Every example below uses the geometry clock, Ω = 16π, M = 2 × 10⁷ and a compact spherical profile of radius 1/16 unless specified. The positive initial impulse supplies one unit of total angular momentum. The measured quantity describes rotation of a tensor pattern. There is no binary orbit in the simulation.

## Reversing the source

At 96 cells per side take the [001] normal, four-site stress and component interpolation and the first moment of the 62 links. Start along the first principal tensor. At the end of the record the [direct field](results.json) gives the following normalized amounts. The inner and outer cubes have half-widths 24 and 30 cells. Use either cube with its own interior storage.

| Reading | Positive kick | Negative kick |
|---|---:|---:|
| Supplied angular momentum | +1 | −1 |
| Mechanical rotation remaining | +0.987357549 | −0.987357549 |
| Interaction contribution | −0.000467374 | +0.000467374 |
| Field inside inner cube | +0.008728878 | −0.008728878 |
| Crossed inner surface | +0.004950171 | −0.004950171 |
| Field inside outer cube | +0.010919189 | −0.010919189 |
| Crossed outer surface | +0.002759860 | −0.002759860 |
| Net impulse required in addition to the kick | +0.000569224 | −0.000569224 |

The difference between the two outward readings is accounted for by the field between the cubes. A finite-time measurement can include the field near the body. There is no assumption that all the lost mechanical rotation has escaped. At the inner cut for the positive kick, rotation of the vector and tensor components contributes +0.007704852 and motion of the spatial pattern contributes −0.002754680. Omitting either changes the conclusion. The split uses the specified spatial generator.

The direct study completed 484 trials and its reduction. All numerical flags were clear. The largest normalized discrepancies were as follows.

| Cross-check | Maximum error, rounded up |
|---|---:|
| Energy including launch work and outward energy | 1.20 × 10⁻¹⁴ |
| Angular balance including the calculated torque | 3.25 × 10⁻¹⁵ |
| Energy and rotation between cuts | 1.06 × 10⁻¹⁴ |
| Displacement against the applicable modal histories | 6.11 × 10⁻¹⁵ |
| Signed peak rotation in 252 comparisons to the earlier direct study | 2.13 × 10⁻¹⁵ |
| Energy and rotation under 20 principal reversals | 1.78 × 10⁻¹⁵ |
| Material and interaction readings with 88 component interpolation changes | 4.45 × 10⁻¹⁶ |

The torque comes from two independent calculations. One compares rotating the actual spatial source with rotating its two coefficients. The other measures the anisotropy of the static subtractions. The numerical error above is what remains **after** including both. To claim conservation without a recipient for torque, the sum of those two contributions would itself have to vanish.

## Why the body diagonal matters

Take the same instrument, start the pattern at a physical angle π/8 and kick it forward about [111]. Both principal response eigenvalues coincide. The earlier paired phase charge has a peak discrepancy of 4.44 × 10⁻¹⁶. The spatial measurement requires +5.6261 × 10⁻⁴ of extra angular impulse by the end. The static contribution stays below 1.07 × 10⁻¹⁸ throughout. This isolates a mismatch between rotation of the emission and rotation of the spatial field even in the plane where the earlier phase symmetry is exact.

In a separate [001] tilted release **without a kick**, the final source term is +8.3322 × 10⁻⁶ and the static term is −1.2351 × 10⁻⁵. The total is −4.0188 × 10⁻⁶. Keep the two contributions separate. The [first mechanical motion](../README.md#what-sets-the-first-reading) and this cumulative torque describe different quantities.

## Refining the measurement while holding motion fixed

The [independent calculation](refinement.md) reconstructs the source torque by convolving the rotated emission patterns against the retarded field. It reproduces eight saved direct histories at every tick. The coefficient of the longer orbital generator comes from the leading error of the link momentum. Both the two-point and four-point component transfers are kept. Changing the generator leaves the material and propagator untouched.

The [full refinement](resolution.json) includes 224 spatial settings and 624 combinations with clock and inertia. In the [overlap check](audit.json), 448 shared direct and spectral histories agree on their peak and final imbalances to within 2.48 × 10⁻¹⁶. The 36 additional direct histories retain the old placement or an extra time step. No overlap is claimed for them.

**The two parts of the rotation measurement need to be tested together.** Hold the emission, motion and component interpolation fixed and apply only the orbital correction. The table counts changes in the absolute peak imbalance larger than 10⁻¹⁰. Each row applies separately to the forward and reverse tilted launch. These are numerical comparisons with shared inputs.

| Stress placement | Component rotation | Smaller imbalance per sense | Larger imbalance per sense |
|---|---|---:|---:|
| Two samples | Two samples | 0 | 312 |
| Four samples | Two samples | 0 | 312 |
| Two samples | Four samples | 312 | 0 |
| Four samples | Four samples | 312 | 0 |

This comparison concerns the change from the original to the corrected orbital operator within each row. It does not rank the absolute errors of all four instruments against an independently known angular momentum. The inference also depends on the preparation. With four sites for both placement and component rotation, releasing from rest gave 75 decreases, three increases and 234 changes within tolerance. The largest increase was 1.081 × 10⁻⁸ on the 32-cell product source about [001].

For the tilted forward launch about [001] with four-site emission, each entry is the signed cumulative imbalance at its largest absolute value. The last column changes the preparation to a tilted release from rest.

| Cells per side | Original orbital, four-site components | Corrected orbital, two-site components | Corrected orbital, four-site components | Corrected four-site, from rest |
|---:|---:|---:|---:|---:|
| 48 | +2.512 × 10⁻³ | −1.717 × 10⁻³ | +5.342 × 10⁻⁴ | −1.328 × 10⁻⁴ |
| 64 | +1.337 × 10⁻³ | −9.347 × 10⁻⁴ | +1.641 × 10⁻⁴ | −3.134 × 10⁻⁵ |
| 96 | +5.650 × 10⁻⁴ | −4.102 × 10⁻⁴ | +3.136 × 10⁻⁵ | −4.134 × 10⁻⁶ |
| 128 | +3.081 × 10⁻⁴ | −2.265 × 10⁻⁴ | +9.866 × 10⁻⁶ | −6.622 × 10⁻⁷ |
| 160 | +1.961 × 10⁻⁴ | −1.455 × 10⁻⁴ | +4.032 × 10⁻⁶ | +5.252 × 10⁻⁷ |
| 192 | +1.359 × 10⁻⁴ | −1.013 × 10⁻⁴ | +1.959 × 10⁻⁶ | +7.298 × 10⁻⁷ |
| 256 | +7.582 × 10⁻⁵ | −5.668 × 10⁻⁵ | +6.425 × 10⁻⁷ | +8.570 × 10⁻⁷ |

The rotating example improves markedly with the four-site component rotation and the corrected orbital measurement together. Applying the same orbital change with the two-site component rule can change the sign. For the unforced preparation at 256 cells the original and corrected four-site readings are +8.5706 × 10⁻⁷ and +8.5703 × 10⁻⁷. The [earlier box comparison](../README.md#separating-the-effect-of-the-boundary) already showed that the static calibration can leave a residual at fixed volume. The table gives no infinite-volume limit.

## Checking the corrected reading at both surfaces

The [direct check](adjusted.md) returned [84 releases and five tests](adjusted_results.json) without a flagged comparison. Each of 28 settings used four-site emission and component rotation and the lower inertia. Both signs of the tilted kick gave a smaller peak imbalance at all 28 settings when the orbital correction was applied. From rest, 15 decreased and 13 differed by at most 10⁻¹⁰. The earlier three adverse rest changes in the wider spectral comparison remain in the record.

The maximum difference in peak or end impulse from the spectral prediction was 2.114 × 10⁻¹⁶. The largest error in accounting for the field between the two cubes was 1.052 × 10⁻¹⁴. These residuals test the balance **including** the calculated torque. The [isolated source study](isolated/README.md) tests how much of that torque changes when the periodic volume and the material calibration are varied separately.

## What this permits

The results distinguish transport across a surface, an error in the angular measurement and a remaining torque tied to the source and calibration. They do not identify a unique physical rotation generator, a material recipient of torque, or a mechanism for a self-gravitating binary. Keep the [prompt binary baseline and its counterexamples](../../../../status.md). No measurement score or registered law changed. The [previous full replay](../regression.json) remains applicable.
