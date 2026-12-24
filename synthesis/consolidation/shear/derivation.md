# Can neighbouring rulers exchange one kind of shear?

22 December 2026 · [Observations](README.md) · [Computations](runs.md)

## A principle stronger than a common time label

Take the author's increasing label $t$ for physical change. Nearby rulers define squared lengths $\gamma_{ij} dx^i dx^j$. A clock normal to a chosen slice gains $N\,dt$. A shift $\beta$ relates spatial labels between slices. The observer records material motion and signals between events. **Could every local grouping of simultaneous events be allowed even in empty space?** That is a new hypothesis. A universe with a preferred grouping behind the records could fail it and still pass the detector tests.

Use $G=c=1$. Assume spatial coordinate freedom, a symmetric ruler, constant coefficients, even parity and time reversal, at most two derivatives in total, minimal metric coupling and no other dynamic fields in vacuum. Write $R_3$ for the scalar curvature of the rulers. Test the restricted continuum action

$$
K_{ij}=\frac{\partial_t\gamma_{ij}-{\cal L}_\beta\gamma_{ij}}{2N},\quad
a_i=\partial_i\log N,\quad K=\gamma^{ij}K_{ij},
$$

$$
S_g=\frac{1}{16\pi}\int dt\,d^3x\,N\sqrt\gamma
\left(A K_{ij}K^{ij}-B K^2+C R_3+D a_i a^i\right).
$$

1. Match the [stationary work](../derivation.md) for arbitrary quiet profiles, including configurations off equilibrium. With $\gamma_{ij}=\psi^4\delta_{ij}$ and $N=\chi/\psi$, $R_3=-8\psi^{-5}\Delta\psi$. The curvature action contains $+C\nabla\chi\cdot\nabla\psi/(2\pi)$ after integration by parts. The action equals minus the static work up to a boundary contribution. This fixes $C=1$. Independent changes in $N$ at constant $\psi$ require $D=0$.
2. Vary shift and lapse before choosing a slice. In vacuum require $\nabla_j(AK^j{}_i-BK\delta^j_i)=0$ and $R_3-AK_{ij}K^{ij}+BK^2=0$. Consider surfaces $t=T(x)$ in Minkowski space with $|\nabla T|<1$. Their rulers are $\delta_{ij}-T_i T_j$ and $K_{ij}=T_{ij}/\sqrt{1-|\nabla T|^2}$ up to orientation. For small displacements the momentum residual is $(A-B)\partial_i\Delta T$ at leading order. Thus $A=B$ if arbitrary small changes of simultaneity describe empty space.
3. At zero slope choose a bend along two axes with principal curvatures $u,v,0$. The flat ambient Gauss equation gives $R_3=-2uv$. The lapse residual becomes $2(A-1)uv$ for $A=B$. Thus $A=B=1$. A single direction or uniform boost misses this condition entirely.

This is the gravitational part of the familiar ADM formulation of GR. [Gourgoulhon, sections 2–4](https://arxiv.org/abs/gr-qc/0703035) gives the geometric identities. [Hojman, Kuchař and Teitelboim](https://doi.org/10.1016/0003-4916%2876%2990112-3) studied a much more general reconstruction. Our test is necessary within a chosen family. The variables already import much of gravitational geometry. No argument here derives freedom to change slices from a finite rate. The conventional spherical constraint and minimally coupled fluid recover the [prior radial work](../dynamics/derivation.md).

One clue for a microscopic model is the identity in orthonormal axes

$$
K_{ij}K^{ij}-K^2=-2\sum_{i<j}(K_{ii}K_{jj}-K_{ij}^2).
$$

Each term is a signed area determinant. An isolated one-direction change contributes zero. Equal changes in two directions and opposite changes have opposite signs. Independent positive costs for changes of length cannot generate this indefinite quadratic expression directly. A signed exchange around a face is worth testing. This identity alone supplies no microscopic loop or positive energy proof.

[The vacuum calculation](geometry.py) measures intrinsic curvature using first and second spatial differences of the ruler, including Christoffel products. It computes $K$ separately from the analytic embedding. Each setting samples 4,096 positions, repeats the opposite orientation and tests both constraints. The coefficient diagnostic solves the lapse equation alone with columns $(K_{ij}K^{ij},-K^2)$ and target $R_3$. Residual norms divide by the norm of $K_{ij}K^{ij}$ or $\partial_i K$ respectively. [Signed alternatives and refinements](vacuum.json)

## From angular drift to a propagating disturbance

Use a spherical background with lapse $f$, proper radial increment $b\,dr$ and areal radius $r$. A slow azimuthal shift $-\omega(r)$ gives $K_{ij}K^{ij}=r^2\sin^2\theta\,(\omega')^2/(2b^2 f^2)$ and $K=0$. The angular integral yields the earlier [rotation work](../../relativity/motion/rotation.md) with coefficient $A/12$. The angular flux is $J=-A r^4\omega'/(6bf)$. At fixed spin the exterior shift is $2J/(Ar^3)$. We retain boosted perfect-fluid inertia proportional to $(\epsilon+p)/f$ and relative angular velocity $\Omega-\omega$ at first order in rotation.

Write the angular part of the metric using $d\theta^a+S^a(a_t\,dt+a_r\,dr)$ on a unit two-sphere. Take one divergence-free axial vector harmonic $S^a$ and set the odd angular tensor perturbation to zero by choosing angular coordinates. Use a nonrotating star with no perturbed axial fluid current for the wave. For $L=(\ell-1)(\ell+2)$ the integrated squared symmetric derivative $|D_{(a}S_{b)}|^2$ is $L/2$ times the integrated $|S|^2$, by integration by parts and the unit sphere Ricci identity. The mixed rate is proportional to $\partial_t a_r-\partial_r a_t$. The angular rate is proportional to $a_t D_{(a}S_{b)}$. Both are traceless. The spatial curvature supplies the corresponding spatial shear with opposite sign, from the radial extrinsic curvature of the spheres. Up to boundary terms the quadratic action becomes

$$
\frac{\int S_a S^a\,d\Omega}{32\pi}\int dt\,dr\left[
 A\frac{r^4}{bf}(\partial_r a_t-\partial_t a_r)^2+
 Lr^2\left(A\frac b f a_t^2-\frac f b a_r^2\right)\right].
$$

For rigid rotation the angular integral is $8\pi/3$. For $\ell=1$, $L=0$ and the vacuum equations make the flux constant. There is no independent radiating dipole here. For $\ell\ge2$ define $Q=r^4(\partial_r a_t-\partial_t a_r)/(bf)$ and $dy/dr=b/f$. Variation gives $\partial_y Q=Lr^2a_t$ and $A\partial_t Q=Lr^2(f/b)a_r$. Elimination gives

$$
A\partial_t^2Q-r^2\partial_y(r^{-2}\partial_y Q)+Lf^2 Q/r^2=0.
$$

Put $\Psi=Q/r$ and $F=f/b$. The potential for $\Psi$ is $Lf^2/r^2+2F^2/r^2-F F'/r$. The static mass and pressure equations convert it to

$$
V=f^2\left[\ell(\ell+1)/r^2-6m/r^3+4\pi(\epsilon-p)\right].
$$

For $A=1$ this recovers the [standard axial equation](https://arxiv.org/abs/gr-qc/0111066) and [stellar potential](https://arxiv.org/pdf/1207.4651#page=3). [Two numerical evolutions](axial.py) advance $(Q,Q_y/r^2)$ using rulers and clocks, and $(\Psi,\Psi_y)$ using the conventional potential. They share a background, impose a regular centre $\Psi\sim r^{\ell+1}$ and compare $(ik\Psi+\Psi_y)/(ik\Psi-\Psi_y)$ at $60M$ for time convention $\exp(-i\omega t)$, $k=\sqrt A\,\omega$. A static observer there uses $f\,dt$. The ratio compares outgoing to incoming characteristics without absorption. Its phase derivative uses adjacent frequencies in exterior time. The apparatus is hypothetical.

## What passes between experiments?

The weak transverse traceless action has coefficient $1/(64\pi)$ multiplying $A\dot h:\dot h-\partial_i h:\partial_i h$ after expansion and integration by parts. Keep the conventional source term $h:T/2$. For a compact slow source the far amplitude at the retarded time retains the static Green function normalization. For an outward wave $\partial_r h\simeq-\sqrt A\,\dot h$, so the power at fixed source motion scales as $\sqrt A$. With conserved total stress and two tensor polarizations this multiplies the [previous quadrupole expression](../../../gravity/compact_binary/strong_fall/moving_shell/stress/derivation.md). This requires the same matter coupling, no extra radiative channel and negligible dispersion. The odd-wave test alone cannot establish those assumptions.

We test $s=c/v=\sqrt A$, an angular response $1/s^2$ and an outgoing power factor $s$. For $s\ne1$ these are controlled changes of specific terms. Preferred slicing, extra fields, a changed orbital force, different detector couplings or a scale-dependent response could break the link. We have no complete alternative field theory at every sampled $s$.
