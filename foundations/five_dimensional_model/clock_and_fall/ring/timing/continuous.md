# A continuous timing test for one tungsten position

**At 4.31 cm the upper and wide readings cannot both agree to two statistical errors anywhere in the tested region.** The source can move anywhere in a 5 mm ball. The final splitter baseline can vary continuously from 24 to 30 cm and the common interferometer kick spacing from 0 to 5 ms. This includes all sixteen [earlier timing examples](README.md#how-much-separation-builds-up-during-braking). One failed pair rules out agreement on the entire panel under that joint criterion. The instrument did not measure the endpoints of the timing box. They specify the scope of this calculation.

| Reading in radians | Measured | Statistical error | Published reference centre | Published position error |
|---|---:|---:|---:|---:|
| Upper, already scaled | −0.0543451 | 0.0336619 | +0.0508160 | 0.0399777 |
| Wide | −0.2383191 | 0.00599652 | −0.2609880 | 0.01586865 |

The pointwise reference uses its own position errors. The experiment supplies no common displaced reference trajectory in those two bands. The comparison here varies one real position and uses statistical errors once. It does not assign a joint verdict to the published calculation. This leaves the original priority tests, the nine runs, both population contrasts and the [Florence clock](README.md#independent-optical-measurement-and-florence-pulse-timing) unchanged.

## Procedure and bounds

The paths use the existing [two-port exchange](bragg_exchange.py) with completed recoils, the same narrow midpoint steering and the actual upper maximum defining the reported height. The local phase accumulates from the difference of the two Newton potentials in each cloud. The detector subtracts the cloud readings and includes the factor 13 exactly once on the upper path. The source remains stationary. Finite pulse envelopes and the initially selected velocity distribution are still open physical inputs.

Let U and W be predicted minus measured, divided by the respective statistical errors. For every weight a from 0 to 1, the larger absolute residual is at least aU − (1−a)W. For each timing rectangle choose one weight for all four corners. At each corner compute the signed cubic in the three coordinates of a **single** displacement. Bound the linear part by its Euclidean norm and every higher term by its absolute coefficient on the unit ball. Deduct all allowances below. Bilinear interpolation is a convex combination of the corner values at any fixed displacement.

For the exact phase the interpolation error over the two timing coordinates is bounded by the sum of each curvature bound times the corresponding grid spacing squared divided by eight. The following constants give bounds before multiplying by 13 or 1.

* Put b = 0.068 − 0.005 m, T = 0.82 s, C = GmM/ℏ and v equal to a single recoil speed. Every inverse distance has first and second axial derivatives bounded by 1/b² and 2/b³.
* Only two of the four paths shift with the baseline. Its curvature bound is 2C(2T)2/b³.
* In the wide recoil train each of the 25 kick indices contributes twice per path. As the spacing changes, each unshifted path's slope lies between −4v∑i and zero. The upper maximum is after the entire mirror train throughout the box. Its time is independent of spacing and its slope equals −4v∑i. After subtracting it and allowing for the narrow half separation, the absolute path slope is bounded by V = v(4∑i + 4).
* At a moving kick time the position is continuous. Differentiating a term Δv max(0,t−t₀−iδ) twice with respect to the spacing δ gives a contribution of magnitude |Δv|i² at the kick. Its time integral is bounded by that coefficient. Summing gives K = v(4∑i² + 4) per path. Thus kick curvature is at most 4C((2T)2V²/b³ + K/b²). Coincident events at zero spacing use the one-sided limit.

The [computation](../../../../../rip_queue/continuous_bragg.py) uses the [existing time and volume quadrature bounds](return_phases.py) with panels split at every kick. For speed it tabulates the thirteen placement coefficients axially every 0.25 mm. On the central interval of four consecutive nodes the cubic interpolation weights have absolute sum at most 1.25. Multiply the omitted spatial tail by that factor. For the untruncated inverse distance the fourth derivative divided by 4! is at most 1/b⁵ by the Legendre expansion. The four-node product is at most 9/16 of the fourth power of the spacing. The table error is therefore below 1.66 × 10⁻⁹ rad per unit scale. The calculation retains a **conditional arithmetic allowance** of 10⁻⁵ rad per unit scale. It uses floating-point arithmetic.

| Baseline and kick spacing | Rectangles | Lower bound in statistical errors |
|---|---:|---:|
| 24–27.6 cm and 0–3 ms | 4,320 | 2.31828 |
| 24–30 cm and 0–5 ms | 48,000 | 2.00827 |

The weakest extended rectangle spans 26.875–26.900 cm and 4.975–5.000 ms. A [second calculation](../../../../../rip_queue/bragg_audit.py) at its four corners uses direct spatial integration, four panels instead of three, and doubles the time resolution. The largest coefficient change is below 1.7 × 10⁻¹¹ rad. Its lower bound for this rectangle alone is 2.0402. The global conservative margin above two is small. Changes in laser physics or survey assumptions beyond the specified bounds could matter.

~~~sh
py=build/hydrogen-collision-response/env/bin/python
out=build/interval-audit
"$py" -Bm unittest rip_queue.test_continuous_bragg
"$py" -Bm rip_queue.continuous_bragg "$out/stanford.json"
"$py" -Bm rip_queue.continuous_bragg "$out/stanford-extended.json" --max-kick .005 --max-base .300 --nk 200 --nb 240
"$py" -Bm rip_queue.bragg_audit "$out/stanford-extended.json"
~~~
