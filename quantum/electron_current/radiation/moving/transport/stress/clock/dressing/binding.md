# Letting the attraction act on the binding term

[Findings](README.md) · [Protocol](protocol.md) · [Direct ladder](../source.md) · [Implementation](contact.py) · [Signed fit](signed.py) · [Evidence](results.json)

**Question.** Can the same static density chains that attract two bound bodies change their internal interaction in the direction required for common mass and clock scaling? The answer in the following local approximation is negative. The calculation does produce an interaction vertex on the binding term. Both its sign and its magnitude are testable without a rate adjustment.

## One calibration

Use the [exchange-symmetric scalar action](../../transverse/maxwell/action.md) in one spatial dimension, with no external metric or electromagnetic field for this test. The charged masses are drawn in order from $(0.20,0.35,0.80)$. Both neutral masses are $b=0.80$. Use $c=\hbar=1$ and the laboratory rest frame of a held source. The calibrated contact matrix $C$ has only mixed blocks with entries $\lambda_j=\lambda_0(1+j\,0.01)$, $j=+1,-1$. Fix $\lambda_0$ by the 0.98 pole at $a=0.20$ before splitting. The original approximation puts $C$ in the charged two-body equation and iterates density bubbles only for the neutral interaction between bodies.

Here we change one assumption. Use the zero-frequency, zero-momentum mixed block of the summed **neutral** interaction as the local irreducible contact for the **charged** pole. Keep the two-particle bubble in the charged equation. The charged pole is never iterated inside its own contact. This is a choice of truncation. It omits the distribution of exchanged momentum inside a bound pair, other channels, other vertex graphs, self-consistent changes of the propagators and vacuum stabilization. It is not a full expansion of the microscopic action to a given order.

Let $B_f(0)=1/(4\pi m_f^2)$ be the diagonal free density loops, $A=\sum_i B_{\phi_i}$ and $L=\sum_j\lambda_j^2 B_{\chi_j}$. For a single bare multiplier $g$,

$$
 W=(1-gCB)^{-1}gC,\qquad
 W_{\phi_i\chi_j}(0)=\frac{g\lambda_j}{1-g^2AL}.
$$

The requirement $W_{\phi_i\chi_j}(0)=\lambda_j$ for every $i,j$ has precisely one positive solution,

$$
 g=\frac{2}{1+\sqrt{1+4AL}},\qquad 1-g^2AL=g>0 .
$$

This matching replaces the entire original binding contact. Adding it to the old contact would count the original rung twice. Adding a species changes the vacuum loops, so each catalogue is a distinct calibration. Within each one hold $g$ and the bare matrix fixed for all perturbations. The old force, the new force with both binding vertices disabled, and the complete local response separate the change of calibration from the change of vertex.

| Charged masses in loops | Fitted bare multiplier | Minimum static margin | Neutral pole mass | $d\log W_{\phi\chi}/dX$ for $m_f\mapsto e^X m_f$ |
|---|---:|---:|---:|---:|
| 0.20 | 0.940950 | 0.756997 | 0.398321 | −0.251025 |
| 0.20, 0.35 | 0.924399 | 0.725044 | 0.398353 | −0.327135 |
| 0.20, 0.35, 0.80 | 0.921357 | 0.719567 | 0.398362 | −0.341421 |

The minimum eigenvalue of $1-g\sqrt B C\sqrt B$ is $1-g\sqrt{AL}$. It is smallest at zero static momentum by monotonicity of the bubbles. At matching it equals $1-\sqrt{1-g}>0$. Continuing the loops to timelike transfer yields the listed massive poles below the first threshold of 0.40. A zero-mass pole of this same interaction would make the mixed contact diverge for positive finite bare couplings. Matching to the finite flat contact and tuning this propagator to criticality are incompatible here. The old artificially critical model remains a separate control. At 1.01 times its critical strength the minimum static eigenvalue is −0.01. These margins do not establish global stability of the attractive scalar potential.

## The sign follows from the diagrams retained

Differentiate the matrix equation with $gC$ fixed. The variation of an internal density bubble gives

$$
 \delta W=W\,\delta B\,W,\qquad
 d_{ij,f}=\frac{\partial W_{\phi_i\chi_j}}{\partial m_f^2}
 =-\frac{W_{\phi_i f} W_{f\chi_j}}{4\pi m_f^4}.
$$

For positive subcritical couplings the entries of $W(0)$ are positive. Each derivative is strictly negative. An attractive source that lowers all squared masses **increases** the contact strength. A uniform reduction of the masses and interaction scales together would require the opposite sign. For the diagnostic change $m_f\mapsto e^X m_f$ with the bare coupling held fixed, both $A$ and $L$ vary as $e^{-2X}$. Hence

$$
 \left.\partial_X\log W_{\phi_i\chi_j}\right|_{0}
 =-\frac{4g^2 AL}{1-g^2 AL}=-4\frac{1-g}{g}<0 .
$$

The imposed scaling benchmark requires $+2$. This sign test applies to the whole positive subcritical branch of this model. An independently responding bare coupling changes the derivative and would be a further physical assumption.

For a pair $p=(i,j)$ write $S_p=M_p^2$, $E_p=\sqrt{S_p+Q^2/4}$, $N_p=\partial_S\Pi(S_p)$. The response of the charged pole to an increment of the **contact** follows from $1/\lambda_j-\Pi=0$,

$$
 h_p(Q)=-\frac{1}{2E_p\lambda_j^2 N_p},\qquad
 G_{pf}(Q)=\frac{I_{pf}(Q)}{2E_p}+h_p(Q)d_{ij,f}.
$$

Here $I$ is the [leg triangle](../../derivation.md#stress-from-a-boundary-term), zero on absent flavours. Use the actual transfer in the triangle and the exchanged propagator. Keep $d$ local, evaluated at zero momentum. That last simplification has no estimated finite-transfer error. For a held source $s$,

$$
 \gamma_{sf}=-(G W(Q))_{sf},\qquad
 \delta\lambda_{sp}=\sum_f\gamma_{sf}d_{ij,f},\qquad
 V_{sp}=-(G W(Q)G^t)_{sp}.
$$

Both ends have the same vertex. The interaction is reciprocal. The one-ended control generally fails reciprocity. At zero transfer $\gamma_{sf}<0$, $\delta\lambda_{sp}>0$ and $V_{sp}<0$. Re-solving every charged pole with both signs of each of the twelve source directions across the three catalogues reproduced the energy shifts within $2.1\times10^{-10}$ absolute. In the two-species catalogue with a lower 0.20 source, the signed ratios of fractional interval to fractional mean response are

| Forward interaction | 0.20 | 0.35 |
|---|---:|---:|
| Original fixed contact | −15.849850 | −37.063633 |
| Recalibrated exchange, contact frozen | −15.892501 | −37.151433 |
| Both contact insertions | −16.410535 | −37.978963 |

These are regular forward potentials. The unchanged artificial critical test gives −15.008166 and −35.294059 for the corresponding **residues**. The calibrated massive exchange has zero massless residue. Dividing two such residues would be undefined.

## Can any signed weights in the same family succeed?

Hold the three-composition calibration fixed. For each of the six levels, use $x=\partial_{a^2}\log M$, $y=\partial_{b^2}\log M$ and $Z=-\Pi/(S\Pi_S)$ from the [original clock derivatives](../response/derivation.md#4-the-missing-contact-vertex). Given one charged squared-mass slope $u$, one neutral slope $v_j$ for each level and a common $w=\tfrac12\delta\log\lambda_j$, the level slope is

$$
 F_{ij}=x_{ij}u+y_{ij}v_j+Z_{ij}w.
$$

A unit mean and beat response imply both individual level slopes are one for any nonzero gap. The converse also holds. In the matched local model, differentiation of $A$ and $L$ imposes

$$
 w=-\frac{1-g}{2g}
 \left[\frac{\sum_i a_i^{-4}}{\sum_i a_i^{-2}}u+
 \frac{\sum_j\lambda_j^2 v_j}{b^2\sum_j\lambda_j^2}\right].
$$

We also free $w$ entirely while keeping the relative conversion fixed. Both tests permit arbitrary real signs on the external squared-mass perturbations. This includes many perturbations the physical source cannot supply.

| Six-row fit | Minimum worst absolute error against one |
|---|---:|
| Free common $w$ | $[0.01914105616,0.01914105637]$ |
| Induced $w$ | $[0.08503765556,0.08503765577]$ |

For a matrix $H$ with $p$ columns, choose $p+1$ rows. Alternating signed $p$-row minors give a vector $c$ with $c^t H=0$ after padding by zeros. Every proposed vector $\theta$ then satisfies

$$
 \|\mathbf1-H\theta\|_\infty\ge
 \frac{|c^t\mathbf1|}{\sum_i |c_i|}.
$$

For each nonsingular support solve $H_i\theta+\operatorname{sgn}(c_i)e=1$ on that support and bound all six residuals from above. The [224-bit calculation](signed.py) uses the enclosed invariant poles, keeps a lower and upper certificate, and checks all rows. Its selected supports are rows 1, 2, 3, 5, 6 for the free case and 1, 3, 5, 6 for the induced case, numbering the lower then upper level of each composition in increasing mass order. An independent floating-point linear program uses quadrature and the full differentiated matrix. Both paths agree within $10^{-7}$.

The free fit requires $w\approx59.54$ even at its optimum. This is an inverse fit. Allowing $u_i=2a_i^2$ separately, $v_j=2b^2$ and $w=1$ recovers exact scaling by homogeneity. A universal fractional mass shift and a common additive squared-mass shift are different hypotheses. These bounds cannot exclude new flavour structure, a response of the relative conversion, nonlocal binding terms or other underlying dynamics.
