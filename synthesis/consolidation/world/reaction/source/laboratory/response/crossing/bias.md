# Does the installed tungsten perturb the magnetic bias?

[Supplement pp. 2 and 10–11](https://www.science.org/doi/suppl/10.1126/science.abl7152/suppl_file/science.abl7152_sm.pdf#page=10) · [Earlier Stanford field and state, p. 4](https://arxiv.org/pdf/2005.11624#page=4) · [Rubidium data, Table 6](https://steck.us/alkalidata/rubidium87numbers.pdf#page=19) · [Timing alternatives](launch.md)

The tungsten experiment reports a fluxgate reading below 1 mG at 1 cm. The supplementary systematic estimate uses a 0.1 mG field within 9 cm vertically and zero outside, with a reported 52-recoil phase below 3 mrad. The earlier Stanford equivalence-principle run used 41 mG and measured an average vertical gradient of −0.41 ± 0.036 mG/m. The tungsten experiment specifies mF = 0. Take the earlier F = 2 preparation and a uniform vertical 41 mG field as conditional inputs. No field map, measurement direction, installed versus removed difference along the path or verified transfer of the earlier bias is assumed available.

In the weak-field ground-state approximation the upper hyperfine state's shift is half the clock transition shift. For a common background B and installed-minus-removed field d, in mG, the angular energy change is

    ΔU/ℏ = π × 575.15 × 10⁻⁶ (2 B·d + |d|²) rad/s.

A source change parallel to the background and one perpendicular to it can give very different responses. If the experiment's field bound already concerns the total quadratic energy change the cross term must not be added again. Test zero bias and both signs. The choice of detector sign follows the frozen +∫ΔU/ℏ in the arm difference. Integrate over both arms of both clouds before the archive scaling and within-run subtraction. For the box model compute the times inside the slab by solving each quadratic segment exactly. This is a sensitivity to the edges of the assumed slab, which are not a vacuum field solution.

## How large could a smooth field make the correction?

Assume a static source-free nonmagnetic bore of radius r about the atom axis, containing the flight paths for −8 < z < 8 m. Bound the magnitude of the field change throughout this cylinder by b. This is a separate hypothesis, stronger than a single fluxgate reading. Each Cartesian component is harmonic. For an axial Fourier mode k on the side wall only its azimuthal mean reaches the axis. The regular radial solution of u″ + u′/ρ − k²u = 0 is proportional to I₀(kρ), so the axial response is attenuated by 1/I₀(|k|r).

Project the signed dwell times of the four paths onto each mode using Fresnel integrals, with every recoil assigned to its actual time. Transfer the resulting coefficients to the side wall. The mean absolute value A of the resulting periodic kernel bounds the signed integral of the axial field by b A, allowing either sign and arbitrary changes along the wall. The quadratic term is between zero and b² at each point, so its integrated absolute difference is at most 4T b². Apply the archive factor only after forming the phase bound. The threshold inversion uses the upper +8.95 cm band alone. Meeting a necessary field size does not establish a fit.

Use L = 16 m. A real trigonometric polynomial with positive-frequency coefficients aₖ has second derivative bounded by 2 Σ k² |aₖ|. The absolute-value integral of its linear interpolant is bounded by the trapezoid on endpoint magnitudes. The mean interpolation remainder is at most the curvature bound times the squared mesh step divided by 12. For omitted modes I₀(x) ≥ exp(x/2)/3 by integrating over angles up to π/3, and the total variation of the four dwell times is at most 8T. Sum the resulting geometric tail.

For the end effect compare the actual field to the periodic continuation of its side data. Their difference vanishes on the sides and is bounded by 2b on the ends. A positive harmonic majorant is

    2 b J₀(ρ/r) cosh(z/r) / [J₀(1) cosh(8/r)].

Thus the axial remainder per unit b is bounded by 4 exp(−depth/r)/J₀(1) for the minimum end clearance of all paths. The implementation adds a conditional 10⁻⁸ s floating-point allowance and compares two meshes. The inequality is conditional on the specified geometry, unchanged paths, uniform background and field cap. No bound on transverse optical response or unknown fields outside this model follows.

## One physical shape check

Integrate the dipole tensor (3xxᵀ − |x|² I)/|x|⁵ over a uniformly magnetized finite annular sector. Evaluate the axial spatial response and three field components at four hypothetical 1 cm probes along the bisector, just inside, outside, above and below the sector. Normalize the largest of these four predictions to 1 mG. These probe locations are sensitivities. The publication gives no such four readings. Scan directions every degree in the bisector and vertical plane and the perpendicular direction. Solve the quadratic inequalities in signed amplitude between −1 and 1 for the 22 reference successes and separately for all 24. Report intervals of positive length. Preserve both mesh results and flag changes in the number of admissible directions or normalized probe matrices above 0.001. Keep nominal, literal flight, launch-label and retrospective longer-baseline trajectories separate. No magnetic amplitude fitted to these phases is an independent calibration.
