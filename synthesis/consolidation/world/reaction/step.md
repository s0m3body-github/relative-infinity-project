# Can geometry fix the time step?

23 December 2026 · [Prior finite source](propagation.md) · [First emission runs](emission.json)

The induced half-step wave energy balanced the drive in the 32³ time-domain check to within 9 × 10⁻¹⁶ of the reference for Δt = h/2. Omitting the momentum current broke source conservation in every stencil. That does not determine the absolute emitted energy. For the face endpoint at 384 cells and Δt = h/2, the larger absolute sector errors were 0.00446935 or less at T = 1/4 and 0.01832567 or less at T = 1/8. The two sectors differed from one another by only 3.16 × 10⁻⁷ and 5.29 × 10⁻⁶ respectively. A shared error dominated. Shortening Δt to h/3 increased the common error at both durations.

## Prediction fixed before the new runs

Use the same spatial stencil and source. Let m be its mean squared link length in cells, σ = Δt/h, k the physical spatial wave number and ω the temporal angular frequency. For the three simultaneous spatial solutions the fourth moment gives

    λ = k² − m h² k⁴/20 + O(h⁴ k⁶)
    sin²(ω Δt/2) = λ Δt²/4
    k = ω + h² ω³ (m/40 − σ²/24) + O(h⁴ ω⁵).

At low frequency the number of modes in a shell contributes k² dk. Relative to ω² dω its leading correction is 5 h² ω² (m/40 − σ²/24). The squared second-difference source contributes λ²/ω⁴ = 1 − σ² h² ω²/6 + O(h⁴ ω⁴). Through order h² the gradient still points radially. The sum of the relative corrections is (m − 3σ²) h² ω²/8. This expansion assumes the smooth source, negligible temporal aliases, approximately continuous modes before a periodic return and small h relative to the pulse. It is an asymptotic prediction, with no tail bound.

**Freeze σ² = m/3.** This cancels the leading integrated energy error without using a pulse amplitude. It does not cancel the dispersion of a ray. That would require σ² = 3m/5. Check both choices for stability before advancing a wave. Keep the two original pulses and add T = 1/5 and 1/7, including grids with a nonintegral number of time steps in a pulse. Evaluate the original function at each actual time. Keep Δt = h/2 as the control, reusing the existing records. No interpolation of pulse duration or change to a measurement.

For the face rule the dimensionless operator h²λ is bounded above by 5. The average pair product of three cosines is at least −1/3, by checking the corners of the cube. For the corner rule put yᵢ = |cos(kᵢ h)|. The upper bound is 14/5 + (4/15) Σ yᵢ(1−yᵢ) + 6 y₁y₂y₃/5 ≤ 4. Equality occurs at all three cosines −1. The midpoint is bounded by 9/2 by convexity. Consequently the corner choice at σ = 1 is marginal. Its double root −1 allows a linearly growing alternating solution. Keep it as a diagnostic even if its finite-pulse energy converges. The other two choices have strict margin at nonzero frequency. The zero mode has no restoring force.

Use both traceless sectors on all four grids. Retain all projector ambiguities. Report larger absolute error and the actual sign. At 256 and 384 cells the new choice should improve both durations already seen and both held-out durations for each strictly stable rule. A sample where it does not improve counts against the proposal. The numerical time step is a regulator for this pulse comparison. This result cannot select a physical rate of change.
