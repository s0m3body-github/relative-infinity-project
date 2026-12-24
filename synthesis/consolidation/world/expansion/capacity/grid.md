# Which grid changes the answer?

[Physical assumptions and observable](protocol.md) · [Conservative transport](transport.py) · [Checks](test_transport.py)

Follow the same two demands in y = x/a^m. Fixed cells have m = 0 and cells following the expansion have m = 1. Faces are at y = (j + phase)/n, j from −4n to 4n. Use two origins and n = 8, 16, 32, 64, 128 per initial half-width. The analytic profiles stay strictly inside both domains. Exterior cells have zero prescribed demand. The physical supply in one cell is c(a)(a^m/n)³. The occupied fraction follows from the mass in that cell divided by this supply.

The material coordinate at a face is ξ = a^(m−β)y − a^(δ−β)X₀. Integrate q from the final ξ to the initial ξ to get the signed net transfer through the face. The initial mass plus incoming minus outgoing must match the final integral. Use Gauss quadrature with k+1 nodes on the clipped support, exact in real arithmetic for q of degree 2k. Differentiate the face coordinates to compute the slope of each cell mass. Carry the changing physical cell volume into the rate derivative. These calculations use the known transport map. They test the representation of the state separately from errors in time evolution.

For a second, local evolution, start with the same initial cell masses. In time ln a move the upstream fraction across each interior face with velocity (β−m)y + (δ−β)a^(δ−m)X₀. Reverse the signed transfer for contraction. Step at Courant number at most 0.72, with midpoint velocity and closed outer faces. Record the total in the outermost cells of all six marginals. The separable flow permits exactly the product of the three one-dimensional upwind updates per pattern. Verify positivity, unit mass of each marginal, and the maximum request probability. Report the resulting collision error separately. No bound on a smoothed numerical profile follows from an exact transport check.

For cell averages P, the inner-product error is the inner product of f₁−Pf₁ and f₂−Pf₂ by orthogonality. Therefore

    |F_cell − F| ≤ D/(2c) √[(∫ f₁² − ∫ (Pf₁)²)(∫ f₂² − ∫ (Pf₂)²)].

Use the analytic squared norms and measured cell sums. This bounds the omitted covariance for the exact transported profile. It does not bound its derivative g, the upwind error or experimental noise.

Cross expansion and contraction (a = 1.25, 1, 0.8), both widths and both centre laws with both supplies. Reuse shared transported masses. Use k = 1, 4 and 8. Test coincident centres, separations 0.5 and 1.5, gaps just beyond overlap on the axis and body diagonal, and [independently located reversals](clocks_results.json) for 101. At coincidence centre motion makes no difference. For each reversal keep the analytic near-zero rate even if a mesh happens to pass a clock comparison. At a = 1 count changes of the signed primary optical/Cs decision (010) and cavity/atomic decision (011) at the central microwave rate with ℓ = 0. These are diagnostics of false decisions on a finite mesh.

Flag mass or face errors above 10⁻¹¹, a projection excess above 3 × 10⁻¹³, or a Courant fraction above 0.75. Numerical targets for the finest exact transported cells are absolute collision error ≤ 5 × 10⁻⁵ and slope error ≤ 3 × 10⁻⁴. These tolerances do not certify a clock prediction. As an adverse case fix cell supply to 1/8³ even on finer grids. That changes physical capacity by construction. Preserve the false gain, any false overlaps across a gap, and any decision errors.
