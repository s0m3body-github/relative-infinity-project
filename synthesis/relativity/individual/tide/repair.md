# Keeping the two high-mass solutions

The first optical comparison stopped in the [original interval code](../brown.py) when it took a cube root of the total mass in solar units. The earlier helper has domain (0,1). The free modulation and surface controls exceed this domain. Retain both. Form the separation in light seconds by taking the cube root of M/Ω², which is below one for these inputs with M in geometrized seconds. Compute the luminosity, binding derivative and projected velocity directly from this separation. Compare the two formulas within the earlier domain and the independent non-interval formula on both sides of one solar mass. The historical implementation stays executable.

The two original preparations and finite sampling jobs used the original routine within its domain. Preserve their exact packets. Only replace the failed optical job. Check every unchanged file hash and the historical digests of the two revised files before merging. Recompute the inherited interval in the alternative form and require overlap.

The first replacement failed its independent comparison. The unscaled current squared was so small on the absolute 96-bit grid that the lower endpoint was −8.93411 instead of −8.93092. Multiply the current by 10⁶ before squaring and consume the 10¹² reporting factor there. Keep the point comparison and also require interval width below 10⁻¹⁰.
