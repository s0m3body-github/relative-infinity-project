# Can positive links remove the fourth-order work difference?

24 December 2026 · [Predicted sign](../rotation/flux/isolated/drive/placement.md) · [Measured placement contrasts](../rotation/flux/isolated/drive/placement_results.json) · [Original angular and spatial constraints](../directions.md)

Keep the common staggered gradient in the density, momentum and stress channels and the adjoint return. Put pᵢ = 4 sin²(kᵢ h/2), P = Σ pᵢ and Q = Σ pᵢ². Consider a quadratic filter, symmetric in its two transverse axes, extending the [earlier linear one](../derivation.md).

    Sᵢ = 1 − b P + pᵢ/24 + d P² + c Q + e P pᵢ + f pᵢ²
    h² λ = Σ pᵢ Sᵢ².

The linear part keeps the spatial correction isotropic and the geometry step σ² = 40 b/3 in pitch units. With x = kh, zᵢ the squared direction cosines and sⱼ = Σ zᵢʲ, the next coefficient of gᵢ²/(k² zᵢ) is

    b² + 2d + (b/6 + 2c) s₂ + X zᵢ + Y zᵢ²
    X = b/12 + 2e,   Y = −3/320 + 2f.

Set X = Y = 0 and c = −b/12 for full directional agreement at this order. Also examine a weaker condition for an isolated spherical drive. In the [work expansion](../rotation/flux/isolated/drive/leading.md) the orientation average of the gradient term is proportional to X + 10Y/11, and the dispersion contribution to b/6 + 2c + X + 15Y/11. These ratios follow by integrating even powers on the unit sphere. Cancel both independently of width or duration. This fixes

    c = −b/12 − 5Y/22,   e = −b/24 − 5Y/11,   f = 3/640 + Y/2.

For Y ≠ 0 this leaves angular errors in individual rays. Neither condition changes the two-site or four-site stress placement term. A diagnostic with the longer signed placements separates the effects. Retain the original 62 links as a control.

## Search before the pulse comparison

First scan geometry alone. Enforce the original fourth angular condition of the actual off-centre bonds by solving its quadratic in d at fixed b and Y. With positive bonds of Manhattan range five the mean squared length is between 1 and 25. Include b from 1/40 to 25/40. In addition to Y = 0, examine Y in steps of 1/2000 from −0.08 to +0.08. Allow both roots and retain the best adverse settings. No work observation or detector value enters a parameter choice. A grid can locate a candidate but cannot certify either positivity or exclusion on a continuum.

Check every nonzero displacement in the support. Distinguish the raw minimum coefficient, the extrema of the filter and stability on its own geometry clock. Include the old geometry clock as a control. A positive self-adjoint square alone does not ensure nonnegative individual bonds. A viable branch needs an independent exact check of the angular moment, bond signs, no extra zero mode and wave stability over the whole frequency band before it could be used as a replacement. A diagnostic is separate from changing the registered physical law.
