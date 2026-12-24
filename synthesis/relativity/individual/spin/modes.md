# Do the tabulated stellar modes change the spin-work limit?

Retain the [same geometry, survey, inertia and 0.25 amplitude share](protocol.md). Replace a single return time by the entire finite list of times and weights in each archived stellar response. This checks sensitivity to that approximation. Additional physical modes missing from the archive and the validity of rescaling these particular interiors are separate questions.

For dimensionless frequency t, tabulated times tⱼ, weights aⱼ and previously used return time T, the error in the complex return is exactly

$$
\left|\sum_j a_j e^{-i t(t_j-T)}-1\right|.
$$

The rotation by T makes a uniform bound inexpensive. Use the full rectangular mass and radius ranges to enclose each star's t. On each frequency panel enclose the sum at its midpoint and add the half-width times the sum of aⱼ |tⱼ−T| over retained modes. Add the entire weight of terms with aⱼ ≤ 10⁻¹⁴, since each omitted phasor has magnitude one. This handles very long delays even when a derivative estimate there would be poor. Keep the actual binary64 weights without renormalizing them.

Reduce each argument by a verified multiple of π/2 and require residual magnitude below one. Use the previous interval cosine and a degree-19 sine with a degree-20 remainder bound. Use 96-bit outward rounding and check against the complex implementation on panel endpoints. Compare 64, 256 and 1,024 panels. Take the smallest valid bound over the three covers. Keep the normalization and tail budget visible.

For primary and secondary errors e₁ and e₂ the amplitude error is at most E = [y e₁ + x e₂]/[4(x+y)], with x and y the stellar masses. The single-return amplitude has magnitude at most one, so the power error is at most D = E(2+E). Let P be the previous uniform upper power and R₀ the previous lower separation. The original power p is at least 1/4 by the reverse triangle inequality. If D < 1−P, a lower bound for the new separation follows from the ratio of the two formulas for R,

$$
R_{\rm modes}\ge R_0\frac{1-D/(1-P)}{1+4D}.
$$

Independently, raise each previous upper bound on Q(w) by D[1+wfₘₐₓ/(1−fₘₐₓ)], using a whole-box upper enclosure for the feedback. Check the two earlier stellar states against the full tabulated response. This calculation carries certified numerical margins conditional on the discrete input data.
