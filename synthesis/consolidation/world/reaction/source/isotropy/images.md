# A bound on the returning wave in an enlarged box

24 December 2026 · [Fixed comparison](comparison.md) · [Earlier isolated pulse](../rotation/flux/isolated/motion.md)

A seven-site maximum displacement per tick makes it expensive to propagate a point pulse to the boundary of its exact support. Bound the amplitudes of all periodic copies instead. The quantity bounded here is the dimensionless discrete impulse at each required spatial separation and lag before contraction with the source. It is separate from the stationary calibration, accumulated roundoff and any error in the proposed physics.

Write Λ = h²λ, t = (δ/h)². With zero previous field and unit first sample the j-th impulse has spatial transform U_{j−1}(1−tΛ/2), the Chebyshev polynomial of the second kind. For one angle shifted by i log u, u > 1, write Λ = V + i sin(k₁) Z. This follows by replacing p₁ with 2−(u+1/u)cos(k₁)+i(u−1/u)sin(k₁). Both V and Z are real polynomials in the three unshifted p coordinates.

For D > 0 place 1−tΛ/2 inside the ellipse of squared semiaxes 1+Dt and Dt. The required inequality after clearing positive factors is

    D(V+D) − t D V²/4 − (1+Dt)(p₁−p₁²/4) Z²/4 ≥ 0.

The left side decreases with t. Test the maximum admitted step for each model, rounding its square upwards, on the full cube with rational tensor Bernstein coefficients. Use the same rational midpoint as the numerical pulse, and the original stored floating coefficient interpreted exactly for the 62 links. The candidate D values are set at the axial zero plus a specified allowance, before any mechanical comparison. Retain all failed enclosures. A failed bound does not establish a physical instability.

On that ellipse |U_{j−1}| ≤ j s^{j−1}, where s = √(1+Dt)+√(Dt). This follows by summing j powers from s^{j−1} to s^{1−j} in the complex parametrization, and by the maximum principle inside. For a finite trigonometric polynomial, shifting one integration contour bounds every coefficient of order m by this maximum times u^{−|m|}. Sampling N points per axis in place of integration adds aliases of order at least N−r for any separation with each coordinate of magnitude at most r. Replace the three integrals one at a time. On the other two real axes the averages and the phase factors have norm at most one. Summing both tails on each axis gives

    6 j s^{j−1} u^{r−N}/(1−u^{−N}).

This controls the infinite-lattice impulse without assuming a sharp relativistic front. Choose a sufficient N with outward rational bounds for s and an error below 10⁻²⁶ for the last lag. Keep an exact small finite-support control and a larger numerical grid as independent checks. No bound on a final rotation follows from the impulse estimate alone.
