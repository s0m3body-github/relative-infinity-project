# Vary only the scalar kinetic coefficient

[Author forecast](speed_forecast.md) · [Earlier travelling derivation](scalar_inertia.md) · [Pressure and gradients](binding.md)

Matter speed is one. Let \(s_0=1/2,\;\Omega_0=\pi/192,\;\kappa_0=\lambda\Omega_0^2\). The scalar Lagrangian density is
\[
  \frac{1}{2\kappa_0}\left[\frac{s_0^2}{s^2}h_t^2-s_0^2 h_x^2-\Omega_0^2 h^2\right].
\]
Matter still sees \(1+h+b\). In the normalized wave equation this requires changing \(\Omega=\Omega_0 s/s_0\) and \(\kappa=\kappa_0(s/s_0)^2\) together with speed. The static source equation, field energy and individual charges stay fixed. Holding the normalized frequency fixed would change the range of the field.

For a regular comoving family, its real profile and proper frequencies vary first at order \(V^2\). Differentiating the matter momentum at zero gives the integrated matter energy plus stress. A translating field with \(h_t=-Vh_x\) adds \(\int h_x^2/\kappa\). Subtracting the static field energy plus stress already in the total gives the earlier identity. Write \(B=LP_0\) for the signed static boundary term and \(G=2E_{\rm grad}\). At constant nonlinearity and zero background we have
\[
 M=E+B+(s^{-2}-1)G,\quad S=E-B+G,
 \qquad M-S=2B+(s^{-2}-2)G .
\]
Thus \(M-E=3(S-E)+4B\) for the original speed and \(M-S=2B\) at the predicted speed. At zero boundary stress, the cancellation is independent of the number and charges of co-moving components satisfying these identities. The result requires localization, finite energy, the stated coupling, a differentiable translating branch and no additional support. It does not cover arbitrary composites, moving radiation or finite-velocity Lorentz invariance. A nonzero scalar gradient energy makes this speed unique for unit response on that branch.

## Numerical challenge

On 128, 384 and 768 rings use all ten single charges, plus two joint equilibria, at the inferred load, 0.05 and 0.5. Include the author's forecast load for the principal pair. The static comparison uses independent integrals of matter energy, gradient, scalar charge and seam stress. Solve anew for each signed velocity with the travelling scalar coefficient and comoving length. Use the actual sampled total momentum with a sixth-order spatial derivative. Take centred slopes at 0.02, 0.01 and 0.005, both fourth-order estimates and their sixth-order extrapolation. Retain the seam amplitude because the phase can twist there. Compare measured S/M, each individual residual, pressure correction, and signed pair contrasts on all grids. Report the author's rounded numbers without tuning or assigning experimental error bars.

Independently apply opposite initial slopes on the 384 ring. Measure the combined matter and sourced-field momentum and the four centre definitions of the [earlier experiment](scalar_inertia.md). The free incident field is evolved separately at each speed. Two scalar substeps keep the fastest wave inside the stability range. The local incident gradient is the initial slope times \(\cos(\Omega t)\) before corner return. Normalize by its integral or the appropriate second difference. Compare mesh and slope changes. A unit passive charge to inertia ratio need not imply agreement of the centroid accelerations of deformable objects.
