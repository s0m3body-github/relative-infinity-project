# An independent weak-pulse calculation

The [duration sweep](pulse_duration.md) has returned. At T = 1536 the single-hump even response changes by more than its size on refinement. The oscillating pulse at the same duration has a similar sensitivity without feedback. An independent weak-field calculation tests the [previously fixed derivative prediction](derivative_forecast.md) without subtracting nearly equal finite-amplitude phases. This analysis was designed after seeing those discrepancies.

Take \(m=1+B f(t/T)\) and write the bare wave as
\[
 u=e^{-i\omega\int_0^t m\,dt'}(u_0+B u_1+B^2u_2+\cdots)
\]
with the same convention for v. The prescribed mass is uniform so \(v_j(t,x)=u_j(t,-x)\). Subtract the continuum stationary equation exactly. With \(D_j=2\operatorname{Re}(v_0^*v_j)\), the two equations to integrate are
\[
 i(\partial_t+\partial_x)u_j =
 v_j-\omega u_j-|v_0|^2u_j-D_j u_0
 + f(v_{j-1}-\omega u_{j-1})
 -{\bf1}_{j=2}(D_1u_1+|v_1|^2u_0).
\]
The perturbations start at zero. The carrier time cancels from the calibrated difference. The coefficient of the sign-even centre phase in clock time is
\(-\operatorname{Im}[u_2/u_0-(u_1/u_0)^2/2]/\omega\).
Use the old A-minus-B convention and multiply by \(B^2=10^{-6}\). This is a derivative at zero amplitude. Preserve both finite amplitudes of the original experiment.

Use a centred sixteenth-order spatial derivative and fourth-order Runge–Kutta time stepping. Compare 6, 8 and 12 points per unit, independently halve the time step at 8, and compare the old length 384 with 2176 to examine radiation returning during the longest observation. On the long ring the original stationary tails are set to zero beyond 200, where their amplitude is negligible. Preserve the switch-off reading, the same three recovery endpoints and the final 256-unit mean and slope. Report the two individual clocks' charge variations through second order. The sign-even signal measures accumulated clock time. A nonzero value does not imply a permanent change of frequency.

Separately, at the end of a hump the common carrier time differs from lab time by \(BT/2\). At the same elapsed carrier time after the pulse, the quadratic term changes by minus \(B^2(T/2)\) times the derivative of the first-order clock difference. The oscillating pulse has zero area. This is a different observation convention, retained as a diagnostic alongside the original lab endpoints. Slow excitation can leave a transient even in the weak limit. No adjustment of the original score or change to the feedback dynamics is made here.

## Short-wavelength numerical control

The unfiltered first pass at `68b7d5a` grew without bound on long integrations. For the oscillating drive at duration 1536 on the 8-point mesh, the second variation of charge reached order 10⁸⁴. Halving the time step retained the instability. Reject the long integrations even when a scheduler receipt reports completion. The centred derivative has a second zero at the shortest grid wavelength. A numerical control at that wavelength now checks this defect directly.

The second pass adds a Kreiss–Oliger term on the perturbations with Fourier symbol \(-\epsilon n\sin^{16}(k/(2n))\). This vanishes to order 15 in grid spacing for a fixed physical wavenumber. Use both 0.5 and 1 for the strength and retain spatial and temporal refinements. This numerical filter also requires a comparison of the actual phase, since successful stabilization alone cannot establish accuracy. Flag charge variations exceeding 0.001 before amplitude scaling and check a long single-hump example separately. Use the original unfiltered revision to reproduce the instability.
