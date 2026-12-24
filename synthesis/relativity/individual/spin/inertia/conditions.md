# What must the optical and spin measurements allow?

Follow-up to the [2019 comparison](hermes.md) and [adaptive bound](hermes-edge.json). Freeze the same fixed quarter, model 577 primary, profile inertias, actual period, spectroscopic two-error box and zero external drift. The 97-mode return and an arbitrary normalized companion remain separate. Use the same geometry for both laws inside any paired example. A necessary restriction on a single input is useful even in the absence of the full joint covariance.

1. Can last-digit rounding hide the gap to one printed eclipse error? The most permissive lower edge is 9.0895 − 0.0235 = 9.066 in 10⁻¹² s/s. This only varies the printed timing centre and error. The optical numbers stay fixed. Preserve the annual and ellipsoidal checks.
2. For the two-error eclipse lower edge 9.044, enclose every possible primary and secondary mass, both radii, both projected velocities and the smallest allowed spin-up. Repeat at 9.0425, the enlarged two-error edge with both digits free. Show which edges of the earlier example are forced. Do not treat marginal bounds as a joint fit.
3. Repeat with an unrestricted complex companion return of modulus at most one with the same numerical padding. All comparisons retain the given primary spectrum. A positive result under the looser bound alone leaves feasibility open.

The projected speeds are proportional to the other star's mass divided by total mass to the power 2/3, times sin i. Use monotonicity in each mass and the inclination limits. The primary velocity imposes a global upper limit on secondary mass by bisection. The zero-spin magnitude G is increasing in both masses. Use the same 96-bit outward rounding and response tables as before. Inside each frequency panel, interpolate the padded absolute bounds at the two ends of the touched segment. A chord between absolute bounds dominates the absolute value of the chord between signed values. Each endpoint already includes the full second-moment padding. Include any internal knots.

Let P bound the zero-spin delayed magnitude, L the target magnitude and f₁, f₂ the feedback coefficients. A necessary condition for spin-up fractions u,v between zero and one is

$$
f_1 u + f_2 v \ge 1-P/L.
$$

Use upper bounds for both f's. Divide the nonnegative part of the right side by the sum of those upper bounds for a lower bound on the actual feedback-weighted mean tracking fraction. For each individual spin set the other to one and solve the inequality. A negative lower bound imposes no restriction.

Refine masses and radii jointly through 32, 64 and 128 divisions along each axis wherever the widest target remains possible. Continue near the fastest rates. Count every final cell with its correct volume including cells excluded by velocity. The processing limit always retains unrefined cells at their conservative bounds. Recheck the independent example by direct summation. Keep the two thresholds, both response assumptions, full coverage and signed residuals. This experiment uses the timing readings to constrain the optics retrospectively.
