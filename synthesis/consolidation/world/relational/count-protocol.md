# Does an integer return count suffice to advance both clock records?

25 December 2026 · [Initial protocol](protocol.md) · [Existing numerical histories](exchange-results.json)

**This is a retrospective check.** The direct trajectories and the first two intervals were available before this derivation. No independent prediction credit attaches to agreement. The proposed comparison replaces continuous evolution between hits with a calculation indexed by the returning pulse.

Use the initial rest chart and the same launch, inertias, perfectly elastic instantaneous reflection and free flight as before. Let u = t − x and v = t + x. For left interval i write Xᵢ² and Yᵢ² for the increments of u and v divided by 2L. Then the left clock advances by 2L XᵢYᵢ in proper units. The first interval has X₁ = Y₁ = 1. The right clock first advances by L and subsequently by 2L XᵢYᵢ₊₁, because light carries one unchanged null coordinate to the other body.

For left and right masses m and M, the total energy plus momentum is U = m + M + 2k and energy minus momentum is V = m + M. A left-moving packet contributes zero to U. Immediately after the right reflection the two material contributions are mYᵢ/Xᵢ and MYᵢ₊₁/Xᵢ. A right-moving packet contributes zero to V. Immediately after the next left reflection the material contributions are mXᵢ₊₁/Yᵢ₊₁ and MXᵢ/Yᵢ₊₁. Thus

    M Yᵢ₊₁ = U Xᵢ − m Yᵢ
    m Xᵢ₊₁ = V Yᵢ₊₁ − M Xᵢ.

This two-variable linear map has determinant one and trace 2 + 2k(1/m + 1/M). Each coordinate obeys the same second-order recurrence. Test it with exact rational arithmetic using only the two launch ratios k/m and k/M. Compare both unwrapped local oscillator readings at each of the 16 hits for each of the eight mass and energy preparations. Use the original relative-or-absolute threshold of 10⁻⁹. No coordinate histories, velocities, propagation times or observed readings may enter the recursion. Replay the full eight returns without fitting. Keep the two versions of the dynamics available.

**When could a single interval reject a fixed-period clock?** Use a known rest separation L = 1. Each endpoint of the left phase has an error of at most 1/512 cycle. For a known gain compare the intervals of possible indicated cycles for the exact period and the fixed 2L control. Repeat allowing an unknown fixed gain between 0.9999 and 1.0001 for the five-cycle oscillator. For one interval, the smallest moving reading must strictly exceed the largest fixed reading, including ±1/256 cycle on each difference. Report the first such interval through eight or leave it unresolved. This bound allows different nuisance values under the two hypotheses. It is conservative for an entire history with one common gain. Losing the integer count is a separate failure.

**What this can remove.** The recurrence might eliminate continuously stored trajectory variables for these contact readings. It retains the underlying dispersion, preparation and vertex law. A smaller calculation does not by itself remove a physical assumption. A finite reflection delay, loss into another channel, external forces or a measurement between hits changes the problem.
