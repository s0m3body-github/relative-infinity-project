# What if only one field reading is available?

[Magnetic response and measured input](bias.md) · [Earlier four-probe calculation](bias_results.json)

The supplement reports less than 1 mG at 1 cm. The previous sensitivity used four hypothetical simultaneous constraints. Instead impose one 1 mG field-magnitude limit at a time. Sample potential locations 10 mm inward and outward from the curved sides, above and below the flat faces and beyond both radial ends. The precise fluxgate location, its orientation and the field in situ are unknown. This does not cover every surface normal near edges or spatially varying magnetization.

For a uniform magnetization vector m let Pm be the vector field at a probe, in mG. Compute P with separate angular panels. At the sampled positions write m = P⁻¹u with ‖u‖ ≤ 1. On the four paths let A be the signed time integral of the field response matrix and Q the signed integral of its transpose times itself. Allow any magnetization direction. Under a uniform vertical 41 mG background an upper bound on the absolute change in physical phase is

    π × 575.15 × 10⁻⁶ [82 ‖e_zᵀ A P⁻¹‖₂ + ‖P⁻ᵀ Q P⁻¹‖₂].

The bound allows the two terms to reach their extremes separately. Replace the row by the full matrix for an arbitrary common bias direction. In a separate sensitivity add the measured earlier gradient as a linear variation of the vertical field −0.41 z mG with z in metres about the ring. The earlier average gradient does not imply a linear profile.

Use +8.95 cm for the nominal and literal-flight clocks and −11.14 cm for the label-based example, retaining the original independent bands and placements. Compare the absolute threshold in physical phase to the bound at each probe. Flag mesh changes over 1 µrad. This is a continuous bound over orientation at discrete probe locations using numerical quadrature. A bound above the threshold cannot establish a solution.
