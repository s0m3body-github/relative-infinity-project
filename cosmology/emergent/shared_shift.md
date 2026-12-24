# Why recalibration can remove a large static bias

[Stationary profiles](log_dressing.md) · [Raw comparisons](log_dressing_results.json)

The factor near eight in the shared AC comparison is already known here. Can its magnitude and sign be obtained from the bare waves without fitting? Let \(W_i=(4\cos a_i)^{-1}\partial_{a_i}\rho_i\) and \(\rho\) be the sum of the bare sources at unit mass. Define
\[
 D_p=\int(W_2-W_1)(x)\int \rho(y)\left(|x-y|^p-|y|^p\right)\,dy\,dx.
\]
Use the common imposed log mass b and write \(z=\mu e^{-b}\). The even periodic Green function expanded around the source gives at first order in \(\alpha=g/c_s^2\)
\[
 \partial_\alpha\log(\omega_2/\omega_1)|_0 =
 D_1/2-z\coth(\mu L/2)D_2/4+z^2D_3/12
 -z^3\coth(\mu L/2)D_4/48+O(z^4).
\]
Here L is the circumference. Only positive-gap derivatives are used. The remote material tails are exponentially small as the circumference grows relative to the clocks. In the half-ring Neumann expression the same expansion follows by summing direct and reflected sources. \(D_2=2(\int\rho)\Delta K\) follows from reflection and the second moment. In a shared field the leading term cancels between environments even when it is different for each composition. The next term cancels only for equal K, leaving a term set by the cubic distance integral. In separate self-fields the factors \(\int\rho_i\) differ, which removes this second cancellation.

Evaluate D directly by quadrature, resolving the cusp on each side. Compare the signed predictions for the change from b = 0 to b = 0.1 with the finite nonlinear solves on path B. Separately compare the zero-coupling derivative obtained by differentiating the stationary system. This is a retrospective mechanism check. It cannot certify uniform accuracy in a simultaneous long-range and small-coupling limit.
