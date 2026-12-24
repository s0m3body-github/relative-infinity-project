# Propagating the same source through a finite field

[Protocol and finite operators](lattice.md) · [98 scheduled jobs](neighbours.json) · [Weak reaction](derivation.md)

Three tests include a comparison of direct spatial updates to the spectral recurrence for all six stencils and both source shapes on a small cube. The larger cubes evolved the eigenmodes of the same update. This avoids separate convolutions at every spatial site. For both time steps the upper bound 12/h² on squared modal frequency lies inside the centred scheme's stability interval.

The simultaneous solutions form a line segment in the order (one axial step, face diagonal, body diagonal, two axial steps). Its endpoints are (2/15, 4/5, 0, 1/15) and (2/15, 0, 3/5, 4/15). Neither the fourth moments nor nonnegative weights fix where to sit on this segment. The two sixth-moment residuals interpolate from (0, 2/15) to (2/3, −2/5). They cannot both vanish.

The next table uses 384 cells per side and Δt = h/2. The final force error is the absolute departure from the unit static inverse-square response, normalized by 1/r². Pulse field error is scaled by r. The directional split is the largest absolute difference of those scaled field readings at eight matched times. Numerical errors here are dimensionless.

| Rule | Angular average | Leading spatial isotropy | Final force error | Pulse field error | Pulse directional split |
|---|---|---|---:|---:|---:|
| Six axes | fails | fails | 3.38 × 10⁻⁴ | 0.001249 | 0.001218 |
| Fourteen, angular choice | passes | fails | 2.70 × 10⁻⁴ | 0.002528 | 0.000996 |
| Fourteen, spatial choice | fails | passes | 8.41 × 10⁻⁸ | 0.001415 | 0.00000207 |
| Face endpoint | passes | passes | 5.57 × 10⁻⁸ | 0.001692 | 0.000000581 |
| Midpoint | passes | passes | 6.87 × 10⁻⁸ | 0.002156 | 0.00000105 |
| Corner endpoint | passes | passes | 2.01 × 10⁻⁷ | 0.002652 | 0.00000168 |

The face endpoint had the smallest directional split and final static force error among the three common rules tested. The simple axis control has a smaller peak pulse field error on this grid. The face rule's peak pulse force error scaled by r² was 0.04162. Its scaled field reading at or before the expected arrival fell from 1.14 × 10⁻⁴ at 64 cells to 4.23 × 10⁻⁸ at 384. The latter maximum occurred at t = r. At t = 1/8, strictly before arrival, one sampled scaled discrepancy was −9.70 × 10⁻¹⁴. These are finite samples. They give no exact finite-speed certificate and supply no physical lattice spacing.

## Follow-up fixed before computation

Use an initially quiet, signed quadrupole perturbation. Let F(t) = sin⁸(πt/T) on [0,T] and zero outside. Use either T = 1/4 or T = 1/8. Put one unit-norm trace-free matrix X at the origin. Let B denote a backward time difference and g the same odd spatial gradient. With δ the unit spatial delta, prescribe

    T⁰⁰ = (Xᵢⱼ gᵢ gⱼ δ) F / 2
    T⁰ⁱ = −(Xᵢⱼ gⱼ δ) B F / 2
    Tⁱʲ = (Xᵢⱼ δ) B² F / 2.

These finite differences commute, so both discrete conservation equations hold. This is a signed disturbance on a background. Its time dependence is driven. It does not derive the material dynamics of a star. Removing the momentum current must break conservation. Radiate the spatial stress with the same operator as the static test and use the transverse projection in the gradient direction at readout. The component wave equation has forcing 8π X B²F δ from the weak coupling A = 4. The centred wave energy on a half step is the integrated squared time difference plus the spatial cross term between adjacent times, divided by 64π. It changes by source work measured with the centred velocity. Verify the finite identity in the time domain on a small cube. Keeping both the diagonal and off-diagonal traceless sectors is necessary because cubic symmetry can split them.

For the unit cube Fourier series, write λ for the nonnegative eigenvalue of −L and cos θ = 1 − λ Δt²/2. The final integrated energy is

    π Δt² Σ_modes λ² |Σ_j F(j Δt) exp(ijθ)|² ||Λ X||².

This follows from the driven oscillator recurrence and |Σ B²F exp(ijθ)| = λ |Σ F exp(ijθ)| after the drive ends. The continuum comparison is ∫ (F‴)² dt / 5. For a normalized diagonal tensor diag(1,−1,0)/√2 and the normalized xy tensor, averaging squared projections over cubic permutations gives (1+S)/4 and (3−S)/6 respectively, S = Σ nᵢ⁴. At a vanishing gradient the transverse direction is undefined. Retain the full energy weight there as an uncertainty, with bounds from zero to one. Compare low-resolution energy and work, sector splitting, signed changes on refinement and the continuum target. Use every stencil, both time steps and the same four grid sizes. Report nonconvergence even if energy balance passes. These are mathematical checks.
