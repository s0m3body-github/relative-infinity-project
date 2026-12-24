# Optical estimates before reading the J0651 eclipse clock

[Motivation](next.md) · [Earlier numerical failures](refit.md) · [Surface intervention](surface.md)

Freeze one spin ratio per experiment for both stars. Use 95% as primary and 90%, 99% and 100% as sensitivity cases. Apply it in the light curve, feedback and transported tensor. Keep the 100% optical case scored also with the old 95% timing assumption. The fixed orientation still has zero angular transport during storage. The primary and companion mode tables remain those of the original spherical interiors. The spin ratios are assumptions. At synchronism the transported and prompt rates coincide by construction.

### Numerical repair

Use the archived training fits and their starting values from the optical-only branch of the [refit](refit.json). The archived records in starts.jsonl retain every solver status. Keep all original held orbit memberships, 690 and 691 frames, both noise calibrations, primary penalty of 616.9 ± 5.0 km/s, the original and alternate relative times, five instrument settings, both apertures and both brightness prescriptions. Do not select an aperture from clock agreement.

Reparameterize each two-error stellar box. At a fixed inclination, the primary velocity is proportional to M₂/(M₁+M₂)^(2/3). Intersect its range at opposite mass corners with the optical velocity limits. For a chosen K₁, write C = P/[2π T_sun (c sin i)³]. Then M₁ = C K₂(K₁+K₂)² and M₂ = C K₁(K₁+K₂)², both strictly increasing in K₂. Invert the first by bracketing and the second by square root, intersect with [220,500] and map a unit interval to the result. Draw the physical radii inside their measured bands and divide by the separation. Inclination stays inside the measured and original geometric ranges. Use a small numerical inset and check all actual constraints afterwards. Unlike the earlier soft penalty this search cannot improve a fit by trading a mass violation against a flux error.

Start from the earlier optical-only fit projected into the box and a second central optical start. Retain the successful old solver as a candidate only for the identical synchronous surface. Use bounded trust-region least squares and include a separate bounded quasi-Newton check on failed and nominal fits. Log all attempted solutions. Select the least training cost among converged, feasible fits without using the held data or the period derivative. Save the optical record before evaluating clocks. Keep the range of rates for converged starts within one training cost unit of the best. This is a local sensitivity check without a likelihood interpretation. No failed search establishes physical exclusion.

### Outcome

Score the same state with GR and both quarter-storage prescriptions using the earlier aperture and temperature controls. Preserve the earlier survey, both eclipse lists, thermal bounds and the preliminary clock. Check every signed prediction by independent mass and velocity calculations. A clock match uses the same two reported errors as before. Report direction and uncertainty of held changes with the paired orbit procedure only if all four fits qualify. Keep the repeated settings and the thermal decision separate. A favorable timing result remains conditional on the stellar assumptions.
