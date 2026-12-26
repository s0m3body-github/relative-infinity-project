# Can a fermion pair have positive D in a stable ground state?

[Protocol](protocol.md) · [First discrepancy](discrepancy.json) · [Follow-up prediction](challenge.md) · [Numerical solver](coulomb.py) · [Run record](runs.md)

**Yes, in the leading Coulomb problem.** A positive value for the ground state is established in the literature. See [Czarnecki, Liu and Reza](https://arxiv.org/abs/2309.10994) and [Freese, Eq. 41](https://arxiv.org/pdf/2412.09664#page=7). We use this as a gauge-field control for the [planar scalar comparison](scalar.md). It changes the binding law and the dimension as well as spin. It cannot isolate the effect of replacing scalar matter by fermions alone.

## State, operators and scales

Take two distinguishable point Dirac particles with opposite charges, $\alpha=e^2/(4\pi)=0.01$ and spin singlet. Keep the leading nonrelativistic kinetic and electrostatic stresses. There is no annihilation channel. Relativistic corrections, radiative effects, spin-dependent forces and gravitational dynamics are outside this calculation. Write $M=m_1+m_2=1$ at this order, $\mu=m_1m_2/M$, $c_i=\mu/m_i$, $\kappa=\mu\alpha$, $x=\kappa r$ and $z=Q/\kappa$.

The [radial solver](coulomb.py) finds the lowest Dirichlet eigenstate of

$$
-u''-2u/x=\mathcal E u,\qquad
\mathcal E=2\mu E_{\rm bind}/\kappa^2,\qquad
\int_0^\infty u^2dx=1.
$$

Here $E_{\rm bind}$ is the signed level relative to threshold. The infinite-volume reference is $u=2x e^{-x}$ and $\mathcal E=-1$. The numerical eigenvector absorbs the square root of the mesh spacing. Brackets below average with $u^2dx$.

## Trace of the matter and field stresses

Use the spatial trace $t$ in units $\mu\alpha^2$, with the centre of mass at rest. The leading point Dirac momentum flux gives $(|\nabla\psi|^2-\psi\nabla^2\psi)/(2m_i)$ for the trace of a real relative wavefunction. After angular integration the dimensionless kinetic weight is $c_i K$ with

$$
K=\tfrac12[(u'-u/x)^2-u u''] .
$$

Write the electrostatic potential as $\Phi=e(1/r_1-1/r_2)/(4\pi)$ with distances from each charge. The spatial Maxwell trace is

$$
\tfrac12|\nabla\Phi|^2=\tfrac14\nabla^2\Phi^2+\tfrac12\Phi\rho_{\rm charge}.
$$

Subtract the divergent point self contacts in the second term. The finite interaction puts half the potential energy at each charge. Keep **both** self fields and the cross term in $\Phi^2$. The numerical transform then reads

$$
W_i=c_i K-\frac{u^2}{2x},\qquad
t(z)=\sum_i\int W_i j_0(z c_i x)dx-\frac{z^2}{4}P(z),
\qquad P=\mu\langle\widetilde{\Phi^2}\rangle,
$$

where $j_0(v)=\sin(v)/v$. The factor $c_i$ in the argument is the centre-of-mass offset in units of the separation. At zero transfer the field trace is $-\langle 1/x\rangle=-1$ and the matter trace is $+1$. Omitting the field violates integrated pressure balance.

For a conserved spin-zero tensor, the three-dimensional trace divided by the state normalization gives $-Q^2D/(2M)$ at this order. The code reports the raw numerical $t(0)$ first and uses

$$
D(z)=-\frac{2M}{\mu z^2}[t(z)-t(0)] .
$$

This removes amplification of a mesh residual at small transfer. In the continuum $t(0)=0$ exactly. Since $P(0)=\langle x\rangle$, the moment is

$$
D(0)=\frac{M}{\mu}\left[\frac{\langle x\rangle}{2}
+\frac13\sum_i c_i^2\int x^2 W_i dx\right]
=\frac{M}{\mu}-1 .
$$

The last step uses $K=u^2/x$, $\langle x\rangle=3/2$ and $c_1+c_2=1$. The result is $3$ at equal mass and $5.25$ at mass ratio four.

## Independent finite-transfer evaluation

Let $m=m_1/M$, $\tau_i=(zc_i/2)^2$, $f_i=(1+\tau_i)^{-1}$ and $F_i=\langle j_0(z c_i x)\rangle=f_i^2$ for the exact ground state. Combining the two Coulomb denominators with the arcsine weight and using the spatial transform of $(r^2+a^2)^{-1}$, namely $2\pi^2 e^{-aQ}/Q$, gives

$$
P(z)=\frac{\pi}{2z}(F_1+F_2-2I),\qquad
I=\int_0^\pi\frac{d\phi}{\pi}
\left\langle e^{-zx\sin\phi/2} j_0(2b x)\right\rangle,\qquad
b=\frac{z(1-2m+\cos\phi)}4 .
$$

Expanding the exponential at zero gives the stated $P(0)$. For the exact $1s$ density the radial average is $v/(v^2+b^2)^2$ with $v=1+z\sin\phi/4$. We integrate this directly and separately evaluate the following derivative. Set $B=z/2$, $X_s=s^2-z^2c_1c_2/4$, $X=X_1$ and $\nu=X/B$. For $0<z<4$, integrating $[(v+s-1)^2+b^2]^{-1}$ over $\phi$ by the tangent half-angle substitution gives

$$
J(s)=\frac{2}{\pi X_s}\arctan\frac{X_s}{sB},\qquad
I=-\tfrac12J'(1)=\frac{1}{\pi}\left[
\frac{2\arctan\nu}{X^2}-\frac{(2-X)B}{X(X^2+B^2)}
\right].
$$

Here $s$ is near one. With $\int (u^2/x) j_0(zc_ix)dx=f_i$, the independently derived trace becomes

$$
\frac{\mu D_{\rm trace}}{M}
=\frac{\pi}{4z}\left[\sum_i f_i^2-2I\right]
-\frac{2}{z^2}\sum_i(c_i-1/2)f_i .
$$

## Open question about Eq. 33

We transcribed the factor immediately outside the square bracket containing $\arctan\nu$ as $1/\nu^2$ in both [the journal version, page 5](https://journals.aps.org/prd/pdf/10.1103/PhysRevD.111.034047#page=5) and [the preprint, page 6](https://arxiv.org/pdf/2412.09664#page=6). We combine the matter and field contributions, including the term from Eq. 34. In the [implementation](coulomb.py), `power=2` preserves that reading and `power=1` tests a separate conjecture.

The terms proportional to $(1-\arctan\sqrt{\tau_i}/\sqrt{\tau_i})/\tau_i$ cancel in the sum. The remaining matter term is $-2\sum_i c_i f_i/z^2$ in units of $M/\mu$. Using $X^2+B^2=(1+\tau_1)(1+\tau_2)$ and $\sum f_i=(2X+B^2)/(X^2+B^2)$ gives

$$
\frac{1}{z^2}\sum_i f_i-\frac{\pi I}{2z}
=\frac{4}{z^3\nu}\left(1-\frac{\arctan\nu}{\nu}\right).
$$

Thus our reading of the printed total differs from the trace by

$$
\frac{\mu}{M}(D_{\rm printed}-D_{\rm trace})=
\frac4{z^3}(\nu^{-2}-\nu^{-1})\left(1-\frac{\arctan\nu}{\nu}\right).
$$

As $\nu\sim 2/z$, the difference starts at $-2/z^2$, inconsistent with a finite forward limit under these conventions. We kept the first failure and [registered nine further comparisons](challenge.md) after seeing it. Replacing just that outside factor by $1/\nu$ agrees with the trace on this branch.

The [direct Maxwell derivation](maxwell/tensor.md) now fixes that power for the photon term alone. It crosses $\nu=0$, recovers the finite heavy-source expression in Eq. 40 and keeps both finite self fields. [Independent component quadratures](maxwell/runs.md) also test the case where longitudinal balance survives removal of those fields. This is a proposed correction to the printed expression without author confirmation.

## What fixes the coupling?

The [microscopic action and operator count](maxwell/action.md) specify the field content, dimension and subtraction for this statement and give the effective scalar matching convention.

In the specified four-dimensional renormalizable Dirac–Maxwell matter basis there is no gauge-invariant scalar matter bilinear of dimension two to multiply $R$. Fixing the variational action and self subtraction fixes the stress used here. To test that restriction, allow a higher-dimension $R\bar\psi_1\psi_1$ operator with a deliberately selected coefficient normalized to $\Delta D=-8F_1$. Its transverse tensor vanishes at zero transfer while its slope changes. It reverses the forward D sign in both mass controls. At finite transfer it tags one species under mass exchange. No coupling was inferred from data.

A composite scalar effective action can contain a curvature term even if neither constituent had a free dimension-four improvement. Its value requires matching the metric response of the underlying theory. This nonrelativistic control does not determine the relativistic matching coefficients of a general gauge or Yukawa theory.
