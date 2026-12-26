# Finite-transfer discrepancy in the Coulomb reference

This amendment follows the first [registered](protocol.md) run. At equal mass and $z=Q/(\mu\alpha)=1/4$, that run gave $D=2.62041$ from the spatial calculation and $-89.36475$ from our transcription of the printed formula. The failed run and original reference stay in the record. The zero-transfer target and scalar calculations remain unchanged.

We read [Freese, Phys. Rev. D 111, 034047 (2025), Eq. 33](https://journals.aps.org/prd/pdf/10.1103/PhysRevD.111.034047#page=5) and [arXiv 2412.09664, Eq. 33](https://arxiv.org/pdf/2412.09664#page=6) with $1/\nu^2$ multiplying the bracket involving $\arctan\nu$. With Eq. 35, $\nu\sim 2/z$, this leaves an uncancelled negative $1/z^2$ term from the last term of Eq. 33. Eq. 41 instead gives a finite limit. Both documents have been inspected. This is a question about our reading and normalization of the expression. We have no author confirmation.

## Predictions after seeing the mismatch

Use $c_i=\mu/m_i$, $M=m_1+m_2$, $\tau_i=(zc_i/2)^2$, $B=z/2$, $X=1-z^2c_1c_2/4$, $\nu=X/B$ and $0<z<4$. The suspected replacement in this convention is $1/\nu$ outside the bracket, retaining its interior exactly. Test this candidate against two field calculations.

1. Keep the existing radial solution and transform of the square of the electrostatic potential. On top of every original case, use first mass fractions 0.1, 0.3 and 0.5 at $z=0.5,1.5,3.5$ on meshes 128 and 256 per Bohr radius and box 36. Require the registered 0.002 absolute D tolerance on the fine mesh. No fitted inputs.
2. Independently evaluate the exponential ground state. With $X_s=s^2-z^2c_1c_2/4$, set $J(s)=2\arctan[X_s/(sB)]/(\pi X_s)$, $I=-J'(1)/2$. The prediction from the electrostatic trace is
$$
\frac{\mu D}{M}=\frac{\pi}{4z}\left[\sum_i (1+\tau_i)^{-2}-2I\right]
 -\frac{2}{z^2}\sum_i\frac{c_i-1/2}{1+\tau_i}.
$$
Require the candidate to agree within $10^{-7}$ in D on the new inputs. Compare numerical angular quadrature to the derivative as a further control. For equal mass test $z=0.1,0.01,0.001$ for the approach of $z^2\mu D_{\rm printed}/M$ to $-2$ while the trace tends to 3 in D. Neither the finite-mass result nor its nonrelativistic approximation establishes anything about full QED at arbitrary transfer.

Keep the first numerical disagreement explicit even if the second expression succeeds. No measurement or literature correction is being announced.
