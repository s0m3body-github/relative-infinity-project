# Check the complete quadratic parameter domain

24 December 2026 · [Geometry protocol](protocol.md)

The numerical scan located no candidate. Two initial tests used an axial component without permuting the coordinates. Preserve that [flagged reduction](survey_results.json). Recheck the tests with the coordinate permutations, then form the bond coefficients independently as exact polynomials in b, d and Y.

The following bounds need only nonnegative bonds. The link weight |r|² c(r)/6 off the origin sums to one. Its mean squared length is 40 b, and no bond has Manhattan length above five. Thus 1/40 ≤ b ≤ 25/40. For the wave vector with j entries π and the others zero in site units, all active filters coincide, with value

    Tⱼ = 149/120 − 6jb + 16j² d + (8 − 120j/11)Y.

The dimensionless eigenvalue 4j Tⱼ² equals the sum over bonds of c(r) times one minus the cosine of the phase. Each term is bounded by 2 c(r) times the sum of the squared active displacement components, by integrality. The separate second moments are 2, so |Tⱼ| ≤ 1 even if the filter can change sign. Take T₁ − 2T₂ + T₃ = 32d and T₃ − T₁ = −12b + 128d − 240Y/11. Then |d| ≤ 1/8 and |Y| ≤ 5/4 is a conservative box.

The coefficients of every bond and the fourth angular residual are quadratic forms in (1,b,d,Y). On each closed subbox bound a form at its centre by adding the exact absolute linear and quadratic deviations over its half widths. Cut only if a coefficient is strictly negative everywhere or the angular residual is strictly separated from zero. Keep the two endpoint signs. Subdivide the remaining boxes and retain unresolved cells at the depth limit. The calculation uses integer arithmetic after clearing positive denominators. A complete cover by strict cuts would exclude the entire declared family. A sampled failure alone does not.

Independently verify all coefficient matrices against direct composition of the finite operators, the original linear filter and the survey. Keep the stronger directional case Y = 0 inside this test. Allow arbitrary signs of the gradient filter, and no stability selection. An exclusion under these weaker requirements would apply under the additional stability restrictions.
