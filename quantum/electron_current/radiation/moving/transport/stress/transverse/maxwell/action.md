# Which curvature terms does the microscopic action permit?

[Study](README.md) · [Photon stress](tensor.md) · [Clock test](clock.md) · [Planar scalar control](../scalar.md)

The answer depends on the fields, the dimension and the permitted derivative order. We use $c=\hbar=1$, signature $(+,-,\ldots)$ and $T_{\mu\nu}=2\,\delta S/(\sqrt{|g|}\,\delta g^{\mu\nu})$. Choose the curvature sign for which $R=2e^{-2\sigma}\Box_\eta\sigma$ in two conformal dimensions. In flat space the matter term $-\xi R|\phi|^2$ contributes $2\xi(\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu)|\phi|^2$. The [original scalar leg convention](../../derivation.md) uses **half** this coefficient. The background is external throughout.

## A candidate with the binding field included

In four spacetime dimensions take two distinguishable Dirac fields with separately conserved species numbers, charges $e_1=-e_2=e$, and no other matter. Take a torsion-free metric, parity invariance, electromagnetic gauge invariance and local operators of engineering dimension at most four. The matter action is

$$
 S=\int d^4x\sqrt{|g|}\left[
 -\tfrac14 F_{\mu\nu}F^{\mu\nu}
 +\sum_{i=1}^2\left(
 \tfrac i2\bar\psi_i e^\mu{}_a\gamma^a\overleftrightarrow{\mathcal D}_{i\mu}\psi_i
 -m_i\bar\psi_i\psi_i\right)\right],
 \qquad \mathcal D_{i\mu}=\nabla^{\rm spin}_\mu+i e_i A_\mu .
$$

Here $e^\mu{}_a$ is the inverse vierbein. Varying the same action that supplies the Coulomb attraction includes the stress of the electromagnetic field. The symmetric field term is $-F^{\mu\alpha}F^\nu{}_\alpha+g^{\mu\nu}F^2/4$. Its electric part is the starting point of the [independent calculation](tensor.md). The covariant derivatives in the matter tensor also belong to this variation. The two parts exchange the Lorentz force. Only their sum has a conservation requirement.

| Candidate operator | Dimension in four dimensions | Consequence |
|---|---:|---|
| $R A_\mu A^\mu$ | 4 | Violates gauge invariance |
| $R_{\mu\nu}F^{\mu\nu}$ | 4 | Identically zero by symmetry. A single curvature contracted with the dual field also gives zero. |
| $R\bar\psi_i\psi_i$ | 5 | Outside the stated basis. The [density control](../coulomb.md#what-fixes-the-coupling) illustrates the resulting freedom. |
| $RF_{\mu\nu}F^{\mu\nu}$, $R_{\mu\nu}F^{\mu\rho}F^\nu{}_\rho$ | 6 | Possible effective operators beyond this truncation |
| $R H^\dagger H$ | 4 | Available if the Standard Model Higgs doublet is present |

There is no gauge-invariant dimension-two scalar material operator in the specified Dirac–Maxwell theory. Its metric variation therefore fixes the spin-independent stress here, once the flat parameters, state, self subtraction and vacuum convention are fixed. Pure metric counterterms, including curvature squares, do not supply a connected two-body insertion on the flat vacuum-subtracted background. The argument does not restrict arbitrary higher-dimension theories, additional fields or torsion. For the minimal Standard Model field content, $H^\dagger H$ gives the single independent matter scalar of this kind. See [the Higgs improvement in the energy-momentum tensor](https://arxiv.org/abs/1101.1624) and [nonminimal Higgs coupling](https://link.springer.com/article/10.1007/s10701-017-0131-2).

## What a composite scalar inherits

Use the relativistic normalization

$$
 \langle p'|T^{\mu\nu}|p\rangle=
 2\bar P^\mu\bar P^\nu A+
 \tfrac12(q^\mu q^\nu-\eta^{\mu\nu}q^2)D .
$$

A canonically normalized complex scalar $B$ has $D_{\rm point}=-1$ from the minimal kinetic term. Adding $-\xi_B R|B|^2$ shifts it by $4\xi_B$ for unit scalar density. This is the [scalar improvement freedom](https://arxiv.org/abs/1712.05316). If one represents the **entire leading transverse moment** of the Coulomb singlet by this one local term, matching gives

$$
 \xi_{\rm eff}=\frac{D(0)+1}{4}=\frac{M}{4\mu}.
$$

That is 1 at equal masses and $25/16$ at mass ratio four. These are effective descriptions of the computed moment in this basis. They are neither new adjustable constituent couplings nor a matching of every gravitational form factor. With explicit long-range photons, the split between a local coefficient and field contributions depends on the retained degrees of freedom and subtraction. The $|Q|$ term in the [direct result](tensor.md) cannot come from a single local curvature term. Derivative operators can also affect the slope of $A$.

The improvement tensor vanishes at exactly $q=0$. One extracts $D(0)$ from the coefficient of order $Q^2$ at nonzero transfer. A forward mass or uniform redshift alone cannot determine it. A dimensional tidal estimate for an atom uses a Riemann component times the squared size. The Ricci scalar is zero in the [ideal Schwarzschild vacuum exterior](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html) even though its tidal tensor is nonzero. Such an estimate does not give a nonzero terrestrial $R|B|^2$ shift.

## The scalar clock has more freedom

The actual [bound clock](../../clock/clock.md) is a different candidate, in **one space dimension**. Take a charged complex scalar $\phi$, a neutral complex doublet $\chi$, and $J=\phi\chi$. Impose the charged phase symmetry, a common neutral phase and the exchange $\chi\mapsto\sigma_x\chi$. Keep the field content and contact channel of the pole model. Write

$$
\begin{aligned}
 \mathcal L/\sqrt{|g|}={}&
 |D\phi|^2-a^2|\phi|^2+
 |\partial\chi|^2-b^2\chi^\dagger\chi+J^\dagger\Lambda J\\
 &-\frac R2\left[
 \xi_a|\phi|^2+\chi^\dagger(\xi_0 I+\xi_x\sigma_x)\chi
 -J^\dagger(\rho_0 I+\rho_x\sigma_x)J\right],
 \qquad \Lambda=\lambda_0(I+\eta\sigma_x).
\end{aligned}
$$

The kinetic contractions use $g^{\mu\nu}$ and the external electromagnetic field is off. The symmetric and antisymmetric channels $j=\pm1$ have $\lambda_j=\lambda_0(1+j\eta)$, $\xi_{b,j}=\xi_0+j\xi_x$ and $\rho_j=\rho_0+j\rho_x$. The allowed matrices follow by commuting a Hermitian matrix with $\sigma_x$. At linear order in static $\sigma$, $\sqrt{|g|}R/2=-\partial_x^2\sigma$. Thus the leg mass insertions for a Fourier component are $2m_i^2+\xi_{i,j}Q^2$ and the contact insertion is $2\lambda_j+\rho_j Q^2$. The contact has a response even at $\rho_j=0$.

This list keeps mass bilinears and one mixed contact with no additional matter derivatives. In two spacetime dimensions $[\phi]=[\chi]=0$. Power counting alone permits $R$ times further invariant functions, including self quartics. In the [planar calculation](../scalar.md), $[\phi]=1/2$ and $R|\phi|^2$ is allowed at dimension three while $R|J|^2$ is dimension four. **Neither scalar study fixes its curvature choices from the flat pole.**

For the interval test set $\xi_a=\xi_0=0$ or $1/2$, $\xi_x=\rho_0=\rho_x=0$. No added parameter was fitted. The calculation retains the constituent bubble in the inverse pair propagator and its consistently varied vertices. An attractive pure quartic of this sign gives a potential unbounded below for arbitrarily large classical fields. Positive margins in the retained two-body problem do not establish vacuum stability of a fundamental scalar theory. Any stabilizing dynamics would require its own stress and a new calibration check.

This is why the ability of a prescribed metric to scale the binding term is a conditional result. A proposed generated interaction must reproduce that vertex, or another interaction with the same tested responses, using its own dynamics. The [neutral exchange calculation](../../clock/response/README.md) currently fails that stronger test.
