# Can the same binding term explain both residual responses?

24 December 2026 · [Stationary preparations](dressed.md) · [Returned comparison](dressed_results.json)

## The earlier result survives a different launch

The 298-job stationary comparison completed with four tests and no flagged trials. The initial self-field changes the result substantially. The sign of the normalized matter-only contrast reverses from +0.00495154 in the unprepared case to −0.00205197 for a field initially in equilibrium. With the new total rest-energy denominator, the combined matter and field impulse follows an independent prediction obtained by differentiating the stationary energy. The following rows hold η = 0 and the incident slope magnitude at 0.0003.

| Load | Length | Static difference in ∂ᵦ ln E | Combined impulse difference | Last mesh change | Co-located ∂ᵦ ln(ω₂/ω₁) |
|---:|---:|---:|---:|---:|---:|
| 0.05 | 128 | −0.00032012 | −0.00031854 | 0.00000428 | +0.000000968 |
| 0.5 | 128 | −0.00325296 | −0.00325140 | 0.00000392 | +0.000093233 |
| 0.5 | 256 | −0.00315722 | −0.00315566 | 0.00000393 | +0.000091071 |
| 1 | 128 | −0.00662218 | −0.00662063 | 0.00000352 | +0.000415871 |

The primary energy derivative contrast was −0.003252953 with the coarser step and tolerance. The corresponding co-located slope was +0.000093230. Testing the clocks separately in their own self-fields gave +0.00686173. Their backgrounds differ in that experiment. The derivative in a shared field is a response to a uniform static offset, distinct from the original +0.10575% finite drift.

At primary load 0.5 and length 128, the combined contrast at radii 8, 16 and 24 was −0.00287805, −0.00325235 and −0.00325140. At radius 8 an outward stress difference −0.00038775 and exterior term −0.00001440 bring the balance to within \(1.54\times10^{-9}\). Material energy and charge centroid displacement contrasts remain −0.00320686 and −0.00406016 with final mesh changes 0.00001111 and 0.00001464. Preparation changes the signs and the response. A residual in the initially undressed experiment alone would be a poor basis for estimating this one.

## Derivation for a stationary branch

Let \(Q_i\) be independent conserved charges, \(h\) the stationary scalar response, \(b\) a uniform external offset in the matter Hamiltonian and \(L\) the ring length. Set \(m=1+b+h,\ g=1+\eta(b+h)\). In this note \(B=\sum 2\operatorname{Re}(u_i^*v_i)\), \(U=\sum |u_i v_i|^2\) and \(K\) is the summed derivative energy density of the two propagation directions. The response density is \(S=B-\eta U\). Write \(G_d=c_s^2 h_x^2/(2\kappa),\ V_d=\Omega^2 h^2/(2\kappa)\), with integrals \(G,V\).

Assume a differentiable family of periodic constrained stationary solutions. The energy has density \(K+mB-gU+G_d+V_d\). Stationarity of \(E-\sum_i\omega_i Q_i\), and the absence of explicit position dependence, give a constant longitudinal stress

\[
 P=\sum_i\omega_i\rho_i-mB+gU+G_d-V_d
   = K-gU+G_d-V_d.
\]

For the second equality multiply each stationary wave equation by its conjugate, sum and take the real part. Integrating gives \(E=LP+\int mB\,dx+2V\). Multiplying the scalar equation by h and integrating by parts gives \(\int hS\,dx=-2(G+V)\). Consequently

\[
 \boxed{(1+b)E_b=E+D},\qquad
 D=2G-LP-\eta\int mU\,dx .
\]

Here \(E_b=\int S\,dx\) at fixed charges. The boundary pressure term is retained even on a large periodic ring. The stationary energy differential \(dE=\sum_i\omega_i\,dQ_i+E_b\,db\) gives a second measurable consequence on a smooth branch with commuting mixed derivatives,

\[
 (1+b)\partial_b\ln E=1+D/E,\qquad
 (1+b)\partial_b\ln\omega_i=1+\partial_{Q_i}D/\omega_i .
\]

Thus **at constant g/c the field gradient energy and boundary stress supply a common correction** to the frozen formulas. A nonzero D by itself need not break universality. The fractional energy correction must differ between bodies or the marginal correction must differ between clock sectors. These are different tests. For example, an exactly common fractional correction depending on b alone would leave both equalities intact.

## Independent tests

Use the stationary solver with b = 0, the original charges and the two separate bodies or both sectors. Compute D from the field gradient, edge stress and overlap. Compare \(D/E\) differences with the saved stationary background derivatives, and separately with the observed integrated impulse. Perturb each charge alone by ±0.004 and ±0.002 in full Q units. Compare the symmetric slopes of E with ω and the slopes of D with the independent background frequency response, including the co-located ratio. Carry both central differences and the fourth-order combination. A background derivative uses a different parameter, so it need not share the finite-difference errors. Keep the two original background steps where available. For extra loads and domains take a centred step of 0.001 at solver tolerance 10⁻⁹. No fitting to a force result.

Use the original 11 combinations of η, load and length. Additional constant-coupling tests change length to 64, 192 and 384 at load 0.5, or 256 at 0.05 and 1. At length 128 also use loads 0.025, 0.125, 0.25 and 0.75. Retain the maximum departure from constant stress and the charge error. Flag failed solutions, charge or energy closure errors over 10⁻⁶, stress variation over 10⁻⁶ and stationary energy derivative errors over 10⁻⁵. Report every signed discrepancy with the earlier clock, static energy and motion measurements separately. The identity concerns stationary states. A time-dependent acceleration law or a clock drift during transient evolution requires additional dynamics.
