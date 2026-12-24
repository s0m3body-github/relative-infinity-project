# Vary charge composition at identical total rest energy

For differentiable equilibrium families at fixed background and load write \(D=(1+b)E_b-E\). On a regular patch where \(E_{Q_i}=\omega_i>0\), equality of all fractional frequency slopes forces \(dD\) to be parallel to \(dE\). In local coordinates \((E,Q_1,\ldots)\) the other partial derivatives of D therefore vanish, so \(D=f(E)\) locally. A global single function requires agreement across any disconnected pieces of an energy level. Connectedness of the parameter region alone is insufficient.

For the two-sector stationary family, at b = 0 the signed prediction is
\[
  \left.\frac{dD}{dQ_1}\right|_E=-\omega_1 C,\qquad
  C=\partial_b\ln(\omega_2/\omega_1).
\]
A cancellation gives a horizontal tangent to D along the energy contour. Compare finite excursions as well. Choose the energy of the 0.60 and 0.85 pair once per domain, load and order. Independently vary the first charge, then solve only for the second using that energy. Record mismatch, pressure, gradient term, D, both frequencies, both slopes and C. Use the zero-load, exchanged and near-base controls. Compare orders 112 and 160. To claim a difference require its magnitude to exceed four times the largest of the grid change, energy mismatch and 10⁻¹². This sensitivity diagnostic is conditional on the stationary branch.

Use the original forecast 0.00374 and keep it separate from 0.003741800, an inferred setting rounded from the first order-208, length-384 solution (job ebffb63257ff4551acf4463556d882ca). Keep 0.5 and zero as controls. Verify the primary sign bracket separately using the previous boundary-value solver. Vary b and each charge independently at increments 0.002 and 0.001 with half-step extrapolation. Compare the two primary solvers and their estimated zero-load errors. Preserve uncertainty when the small residual at the inferred setting is unresolved. The refined setting uses the primary clock curve. Its energy contrast and motion are new questions.
