# Can the same physical links still supply the angular average?

23 December 2026 · [Original angular condition](../lattice.md) · [Local return](protocol.md)

The local trace cancellation requires the adjoint square. It does not imply the old angular quadrature condition on the actual links. Keep these two tests separate. With pᵢ = 4 sin²(kᵢh/2), choose the shortest symmetric linear correction of a staggered derivative

    Sᵢ = 1 − a pᵢ − b Σⱼ≠ᵢ pⱼ.

Rotational agreement through the first spatial correction requires b = a + 1/24 from the sine half step. The squared link moment is then m = 40 b. For the Laplacian coefficients c(d) of −Σ pᵢ Sᵢ² let w(d) = |d|² c(d)/6 off the origin. Require nonnegative individual bonds, unit sum, exact fourth angular moment, no additional zero mode and stability on the old geometry-selected clock σ² = m/3. Use the same signed permutations as before. Recover a = 1/120 first and retain its angular discrepancy. Solve the complete quadratic for a by exact rational interpolation. Check its coefficients at a fourth point. Reject any root with negative bonds or a zero or negative difference factor anywhere in the band. Check the original directional and spatial tests individually, including signed sixth moments. Never select a root from the pulse readings.
