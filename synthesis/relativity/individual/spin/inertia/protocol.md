# Can stellar inertia hide the delay in J0651?

The [thermal study](../heating/README.md) preserved the original two inertia coefficients of 0.2 while changing the primary's delay response. This separate, retrospective experiment assigns the primary the spin inertia of the same spherical profile that provided its delays. Keep the 0.2 control and the fixed quarter of the amplitude. Compare with the corresponding prompt GR rate under identical calibration. No observation is added to the parity register.

## Inputs and prediction

Freeze [the Brown and broad optical calibrations](../../protocol.md), the primary velocity cuts, four early eclipse origins, survey interval, eight subsequent arrivals and eleven adverse times. Use the same instantaneous circular orbit in the eclipse clock's time coordinate. Hold both stellar moments fixed while the spins accelerate. Let each star track between zero and one times the orbital acceleration. Permit even different tracking choices between the two laws for the exact-rate comparison. The prediction is that the delayed law cannot attain the prompt rate on a common geometry with the profile inertias, although a finite survey band may still admit both. Keep all losses. A timing-selected geometry provides only a feasibility example.

Continue to rescale [Istrate et al.'s model 577](https://zenodo.org/records/2634020) to different masses and radii at fixed dimensionless structure. Its native mass is 0.1967 solar masses and its temperature 16,652 K. [Stored radial data](../../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/structure/overlap/data/mesa-models.csv) · [Density calculation and normalization](../../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/structure/overlap/method.md). This is a material hypothesis. The profile was chosen by temperature and its mass is outside the tighter range.

Independently bracket k = I/(MR²) by summing (2/3) Δm r² over the mass shells. Use the inner and outer face radii for the two bounds. Pad the printed enclosed masses and face radii by 10⁻¹¹ in solar units, covering the archived 12-significant-digit rounding. Intersect each shell mass with nonnegative values. Use the terminal mass and face radius in the denominator. This bounds all spherical redistributions within the shells. Repeat for cooler 581 and 582. Check the density-derived archive values against these bounds. Keep the index-1.5 companion for point predictions. As inertia sensitivities include helium coefficients up to 0.14 and carbon/oxygen up to 0.18 using [Burkart et al., Table 1](https://arxiv.org/pdf/1211.1393#page=3). These controls vary inertia at fixed response and are not matched stellar models.

## A limit independent of the companion's spectrum

Write α = m₂/(m₁+m₂) and Z for the full 294-mode complex return of the primary. Retain the same units and [frequency convention](../heating/cover.md). For any companion return B with |B| ≤ 1,

$$
p=\frac{|3+\alpha Z+(1-\alpha)B|^2}{16}
\le\frac{(|3+\alpha Z|+1-\alpha)^2}{16}.
$$

Increase the unit radius by 2 × 10⁻¹¹ to accommodate tabulated normalization. No phase, relative time or mode count is needed for B. Passivity here means a bound on this normalized complex amplitude at the orbital forcing frequency. General dissipative tides need not obey it.

Write f = k₁ A₁ + k₂ A₂, where Aᵢ = 3 mᵢ Rᵢ²/(μ a²) and a is the separation. The largest possible delayed magnitude relative to the smallest prompt magnitude at fixed geometry is Q = p/(1−f). For Q below one, every delayed magnitude is smaller. A measured positive magnitude with symmetric fractional half-width h cannot admit both if h < (1−Q)/(1+Q). At fixed k₂, exact coincidence requires k₁ ≥ (1−p−k₂ A₂)/A₁. The analogous bound applies to k₂. Retain negative margins on failed limits.

Use the hot profile's archived inertia and a rounded-up shell control, the cooler inertia sensitivity, both old 0.2 values, and companion caps 0.18, 0.205, 2/5 and 2/3. The 2/5 bound holds for any spherical density decreasing outwards since M(r)/M ≥ (r/R)³. The 2/3 bound permits even a thin spherical shell at the surface. Keep these tests distinct.

## Continuous enclosure

Enclose the sum Z at 1,025 equally spaced frequency knots using the 96-bit dyadic calculations and trigonometric remainders from the [mode test](../modes.md). At each resolution use a subset of knots. Include both ends of all panels meeting each frequency range. Bound the rectangular components by the extrema over those knots padded by M₂ Δt²/8, where M₂ is the weighted sum of squared dimensionless periods. This follows by the linear interpolation remainder for each component. Use the convexity of |3+αZ|+(1−α) |B| in α. The rectangular bound takes the absolute maximum of each component separately. The complete grid uses 16, 32, 64, 128 and 256 intervals in each mass and the primary radius. Use four times as many frequency panels. Take the greatest possible secondary radius for A₂. No other quantity in this upper bound needs that radius.

Record results across the entire Brown rectangle and separately after rejecting only cells outside the primary velocity windows for all allowed inclinations. Check complete tile coverage, selected exact points, full kernel normalization, the two old overlap states and the elementary homogeneous-sphere limit. Verify the old 120 states under both inertia rules. Hold the original quarter, optical inputs, adverse eclipses and alternate mass-dependent delay study fixed. Temperature, cooling time and lag assumptions play no part in this bound.
