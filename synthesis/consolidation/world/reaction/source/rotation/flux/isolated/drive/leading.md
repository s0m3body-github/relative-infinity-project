# Predicting the work difference from the links

24 December 2026 · [Pulse measurements](smooth.md) · [Gradient stencil](../../../../derivation.md)

The isolated calculations already showed a trend with pitch. This is a subsequent analytic explanation. Use no parameter inferred from the work. On a sphere let h = 1/n, x = kh, cᵢ be the squared direction cosines, sⱼ = Σ cᵢʲ and b = α + 1/24. Expand the symbol at fixed spatial frequency k. The eigenvalue and fractions of its gradient power are

    λ/k² = 1 − 2b x² + L x⁴ + O(x⁶)
    L = b² + b s₂/4 − 3s₃/320
    gᵢ²/λ = cᵢ [1 + x⁴ (b(cᵢ − s₂)/12 − 3(cᵢ² − s₃)/320)] + O(x⁶).

The difference V between the diagonal and off-diagonal weights after cubic averaging has leading angular pattern V₀ = (5s₂ − 3)/12. Its spherical average is zero. The two-site placement introduces a term x² A₂. The four-site placement instead introduces x⁴ A₄. In the following sums (i,j,l) runs through three cyclic permutations.

    A₂ = Σ (cₗ + cᵢcⱼ)(cᵢ + cⱼ)/12
    A₄ = Σ (cₗ + cᵢcⱼ)(cᵢ² + cⱼ²)/64
    U = (5/6) [b(s₃ − s₂²)/12 − 3(s₄ − s₂s₃)/320].

U comes from the gradient fractions in V₀. The last contribution uses the correlation of V₀ with the directional frequency shift L. With H the centred temporal transform of the single smooth drive, the fourth-order angular average affecting work is

    mean(A₄ + U) H² + mean(V₀ L) [2H² + k H H′].

The two terms in brackets differentiate the spatial amplitude λ² and the temporal response H² respectively. All order-two changes in the clock or wave phase are direction independent. The leading second-order expression for the two-site comparison is mean(A₂) H². Multiply each contribution of order p by k⁶ (kh)ᵖ times the square of the normalized radial form factor of the sphere. Integrate over positive k and divide by the leading mean work integral with factor (2/5)k⁶ H² and the same radial form factor. This gives a dimensionless relative work difference. Keep the two placements, both widths, both pulse lengths and the product control in the data. A fixed cubic envelope has a different angular weighting.

Evaluate two integration orders and two cutoffs. Compare the coefficients with the observed work differences at each pitch, including adverse low resolutions. The calculation expands the resolved part of the spectrum. It gives no uniform bound on the high-frequency tail, source sampling or the finite-pitch remainder. The continuum estimate does not enforce equality at any fixed pitch.
