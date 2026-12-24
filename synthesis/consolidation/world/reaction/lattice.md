# A common set of neighbours for the weak field

Pre-registered mathematical test, 23 December 2026. Start with the same linear retarded response for a stationary mass and the two transverse components. Use the same nonnegative weights for the angular projection at the source and for finite exchange in space. This extra restriction is a simplification hypothesis. The lattice supplies a frame, a step size and three spatial dimensions. This is a propagation and force test on specified sources. It cannot establish a gravity theory from a capacity bound.

For integer offsets d, let s = d·d. Divide each shell weight uniformly over all its signed permutations. The operator is

    L f = 6 Σ w(d) [f(x + h d) − f(x)] / (h² s)
    g f = 3 Σ w(d) d [f(x + h d) − f(x)] / (h s).

Use the same L for the static limit and the wave equation with centred second time difference. Use g for the force. For every transverse trace-free source require the angular average of the projected tensor to be 2/5 of the original. The first directional correction to L and g must also be isotropic. Select weights by these equations before computing the signals.

For n = d/√s the angular condition is E D = 0 where D = n₁⁴ − 3n₁²n₂². Cubic symmetry and unit length fix the other moments through fourth order. The spatial condition is E(s D) = 0 by Taylor expansion. The shell means of D, in order of s = 1, 2, 3, 4, are 1/3, −1/12, −2/9 and 1/3. With only the nearest cubic neighbours (s ≤ 3) subtracting the constraints would require −w₂/12 − 4w₃/9 = 0. No positive solution can also meet the angular test. At s ≤ 4 require nonnegative weights. Solve for the whole family. Compare both endpoints, the interior midpoint, the fourteen directions with each individual choice of normalization and the six-axis control. Check sixth moments to expose remaining directional errors.

Advance a periodic unit cube, initially empty, with h = 1/N and Δt = h/2 or h/3. For the normalized Green function use a unit source at the origin times 4π/h³. The source either rises smoothly to constant strength over a quarter time unit or emits a compact pulse of the same duration. Compare f and its radial gradient to F(t−r)/r and its radial derivative at radius 3/16 on an axis and along (1,2,2)/3. The first physical image arrives after the final reading at 1/2. Keep the early numerical precursor and the final inverse-square force error. The domain of the difference scheme can exceed the physical continuum light cone. Excess signal before light arrival is an error. Report mesh changes as diagnostics.

Use 64, 128, 256 and 384 cells per side. Test the spectral solver against direct spatial stepping on a smaller grid, both pulse shapes and two directions. Preserve the exact stencil tests independently of numerical convergence. No fitted wave speed, source strength, distance, cutoff or lattice orientation is allowed. Compare all time samples on the same clock. A free scalar Green function here represents a component of the tensor propagator. Full local matter coupling, constraints during motion and the nonlinear exterior remain open.
