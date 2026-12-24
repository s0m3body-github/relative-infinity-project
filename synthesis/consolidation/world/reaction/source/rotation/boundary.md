# Does the box enter through the calibration or the travelling wave?

23 December 2026 · [Charge comparison](pairing.md) · [Material and field definitions](derivation.md)

On the original 62 links keep pitch 1/n, time step, radius, profile, spring, inertia, hold and observation interval fixed. Change the box side L from 1 to 2, 4 and 8 where the total grid fits in 512 cells per side. Retain the intermediate L = 3. Use a spherical source and the original product envelope, both finite widths, both common-centre transfers, both calibrated inertias and the geometry clock. Include half-step checks. Use [001] where the two cubic sectors are most different. Analyse the two principal releases, the tilted release from rest and both signs of both transverse launches over four periods.

Here b denotes the full squared coupling in either sector, λ the wave eigenvalue and Q = q − q₀. The unit-response field obeys Δy + λy = Δq. Write y = Q − λw where Δw + λw = Q with zero past. Then the exact released force is

    Σ b Δy = B Δq − D Q + Σ b λ² w
    B = Σ b
    D = Σ b λ.

The last term comes from a polynomial in the gradients acting on the propagating field. The first two terms use the static Green function, including the zero-frequency inertia calibration. Calculate each from that box alone. In physical units divide the unit-box λ by L² and b by L³ after using nL sites and inverse width L/R. There is no change in M, Ω or the force normalization.

Compare the two unaltered histories first. In diagnostic copies change only B, only D, and both from the small to the large box. Compare the latter with the full large box and repeat in reverse. No parameter is estimated from the rotation. Report the signed peak mechanical rotation at rest and the full history errors for displacement and mechanical rotation. Compare the two propagation kernels directly. A finite stencil can have a precursor. Keep the two original boxes in the record regardless of how close the mixed calculations come. The mixed calculation is an attribution of a finite-volume effect and earns no prediction credit.

Check each native response against the original acceleration recurrence to 10⁻¹⁰ in normalized units. Record every mismatch above 10⁻¹⁰ after changing both constants separately from numerical reproduction failures. Report the remainder even below that threshold. Use both the raw peak and its change under refinement. Make no continuum claim based on a single resolution or extrapolated power.
