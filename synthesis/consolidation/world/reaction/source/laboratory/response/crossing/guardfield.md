# A field that changes one phase must change the others

[Earlier probes and quadrature flags](probe.md) · [Measured phase protocol](../protocol.md)

For the original 24 cm calculation, revisit all 910 single-probe placements with 5° angular panels and 20 nodes in both radial and vertical directions. Compare to the previous fine mesh. Keep the 1 µrad flag and the earlier flagged comparisons. Assume a 41 mG vertical bias, a uniform magnetization and a single 1 mG vector magnitude cap at the specified 1 cm probe. Every channel uses that same magnetization.

With unit-ball variable u defined by the probe reading, write each direct physical phase correction as gⱼ = aⱼ·u + uᵀQⱼu. Divide both narrow bands by 13 to express them in physical radians. At +8.95 cm a successful correction must give −g₁₆ at least 1.237 mrad to the precision shown. Select any other direct reference success j with correction interval [l,h]. For any signed y the upper bound is

    −g₁₆ ≤ max(yl,yh) + ‖−a₁₆ − y aⱼ‖₂ + max(0, λmax(−Q₁₆ − y Qⱼ)).

Use y = 0 and the projection of −a₁₆ on each aⱼ separately. No optimality assumption is needed. This is a necessary test. An exclusion with a subset of controls holds with all controls, while a remaining probe is unresolved. Retain the original shared misses. Separately impose the paper's 3 mrad estimate as an upper limit on the magnitude of the change in each wide measurement. This stricter check depends on extending that estimate to each gradiometer reading. The single-probe test uses discrete hypothetical locations and numerical quadrature. The orientation bound at a fixed location is continuous.
