# Can a single field fit all the protected readings?

[One-probe bound](guardfield.md) · [Fourteen locations surviving the first bound](guardfield_results.json)

Keep the original 24 cm, the entire set of 22 reference successes and the two earlier shared failures. At each of the 14 locations left by the isolated bound, rotate the 1 mG probe ball into principal coordinates of its response matrix. One point in the ball specifies the magnetization vector for every height, both clouds, both repeats and the installed versus removed difference. Each phase correction is a quadratic. Include both narrow scales once and apply the linear combination for the subtracted observable before dividing by the original uncertainty. At a fixed height the phase change is constant across the repeats so it factors out of the within-run reduction.

For the signed normalized prediction z + a·u + uᵀQu and box centre x with half widths r, the variation is bounded by

    |a + 2Qx|·r + rᵀ|Q|r

with elementwise magnitudes. Drop boxes entirely outside the unit sphere or when any one comparison is excluded throughout the box. Pad the lower bounds by 10⁻⁷ in error units and the squared radius by 10⁻¹² for arithmetic. These are conditional floating-point allowances. Split along the largest weighted half width. Stop on exhaustion, a checked interior example, 250,000 boxes or depth above 58. Retain all unresolved cases. Run both probe resolutions. In the additional strict comparison constrain the magnetic change at every wide height to 3 mrad. For each example retain the unrounded vector, all signed readings, maximum sampled field along the axis and the four independent probe forecasts. No probe position or magnetization is a measured calibration. All examples are conditional.
