# Separating pressure, curvature coupling and pole stability

[Result](README.md) · [Prediction](protocol.md) · [Integration](scalar.py) · [Evidence](runs.md)

## What changes in a plane?

Use the same two scalar masses $0.2,0.8$ and pole $M=0.98$ as the [one-dimensional contact calculation](../derivation.md). Change the loop measure to two spatial dimensions and recalibrate the single contact at rest. The strength has different units. We keep both time orderings in the covariant bubble, work below the two-particle threshold and use $c=\hbar=m_1+m_2=1$. No claim about the full vacuum follows from a pole in this truncation.

Take metric $(+,-,-)$, transfer $q=(0,Q,0)$ and mean momentum $\bar P=(E,0,0)$, with $y=Q^2$, $S=M^2$ and $E^2=S+y/4$. For a conserved symmetric spin-zero elastic tensor in this parity-even model, write

$$
T^{\mu\nu}=2\bar P^\mu\bar P^\nu A+
 \tfrac12(q^\mu q^\nu-\eta^{\mu\nu}q^2)D .
$$

Then $T^{00}=2E^2 A+yD/2$, $T^{11}=0$ and $T^{22}=-yD/2$. Only the last measurement separates the two form factors in this frame. In one spatial dimension that axis is absent. $D(0)$ comes from the leading **slope** of the transverse stress in $y$, even though all forward stresses vanish.

## Reconstruct the tensor before imposing conservation

Suppress the common $1/(8\pi)$ in the loop. For active mass $a$ and spectator $b$, put $\Delta_s=a^2 z+b^2(1-z)-s z(1-z)$. Direct integration of the quadratic gives

$$
L(s)=\int_0^1\frac{dz}{\sqrt{\Delta_s}}
=\frac{2\operatorname{atanh}\sqrt{s}}{\sqrt{s}},\qquad
N=L'(S)=\frac{1/(1-S)-L(S)/2}{S}.
$$

Use $L(0)=2$ and $2\arctan\sqrt{-s}/\sqrt{-s}$ for $s<0$. The constant in the inverse propagator cancels $L(S)$. The insertion on each leg combines two active denominators with parameters $(z\pm t)/2$ and a spectator with parameter $1-z$. Write

$$
\nu=\tfrac12,\quad H=\Delta_S+\tfrac y4(z^2-t^2),\quad
dI=\frac{\nu\,dz\,dt}{2N H^{1+\nu}},\qquad 0<z<1,\quad -z<t<z.
$$

Let $C=(1-z)^2 E^2$, $B=y(t^2-1)/4$. After shifting the loop momentum, the diagonal minimal scalar vertex contributes

$$
(T^{00},T^{11},T^{22})_{\rm legs}
 =\sum_{a,b}\int (C+B+a^2+H,\ C+B-a^2-H,\ C-B-a^2-H)\,dI .
$$

The sum exchanges the active mass once. The $H$ terms matter. The Euclidean average of $\ell^2$ with weight $(\ell^2+H)^{-3}$ is $3H$ in three spacetime dimensions. Isotropy leaves the factor $1-2/3$ in the metric term. Odd terms integrate to zero. The binding insertion is $-\eta^{\mu\nu}L(S)/N$ in this convention.

At fixed $t$ one can check the longitudinal component exactly,

$$
\partial_z[(1-z)H^{-\nu}]
=\nu(C+B-a^2-H)H^{-1-\nu}.
$$

The endpoint $z=|t|$ gives $-\int_0^1 (1-z)\Delta_S^{-\nu} dz/N$ per leg. Their sum $-L(S)/N$ cancels the contact. At zero transfer the numerical leg sum is $-0.1965777215$. Omitting the contact violates conservation at nonzero transfer by the same amount.

A scalar improvement on leg $i$ adds $y\xi_i(1,0,-1)dI$ to the diagonal in our [metric convention](../derivation.md). It is separately conserved. Taking the sum of time and transverse components for $A$, and the difference of transverse and longitudinal components for $D$, gives

$$
A=\sum_i\int (1-z)^2 dI,\qquad
D=\sum_i\int (t^2-1+2\xi_i)dI.
$$

At zero transfer the two weights $z(1-z)^2$ and $(1-z)z^2$ combine to the weight in $N$, so $A(0)=1$. For any finite $Q$, minimal coupling gives $D<0$ and common $\xi_i=1/2$ gives $D>0$ by positivity of the measure. Changing only the lighter or only the heavier leg gives distinct effects. This choice of equal coefficients is an assumption.

The [second evaluation](scalar.py) integrates over $v=|t|/z$ analytically. With $w=yz^2/(4\Delta_S)$, the integrals of $1$ and $v^2$ against $[1+w(1-v^2)]^{-3/2}dv$ on $[0,1]$ are $1/(1+w)$ and $(1-\arctan\sqrt w/\sqrt w)/w$. The second limit is $1/3$. The full vertex calculation uses neither the stress cancellation nor those integrals as input.

## Introduce a growing mode independently

To test the proposed stability diagnostic, define a second, explicitly covariant model with inverse propagator proportional to

$$
P(s)=L(s)-L(S)-\rho N(s-S).
$$

This is a new planar control. The [earlier temporal lattice subtraction](../../derivation.md#stability-of-the-spatial-replacement) depended on energy in one frame. It has no unique continuation to this dimension or metric vertex.

For $\rho=0$, $L'>0$ implies one subthreshold pole. With $0<\rho<(L(S)-2)/(SN)$, $P(0)<0$, $P(-\infty)=+\infty$, $P'(S)>0$ and $P''>0$ below threshold. There is exactly one additional root on the negative axis. At $\rho=0.01$ it lies at $s=-15.91186966$ with slope $-0.22136451$, opposite to the massive slope $+23.61411452$. At rest the new root admits exponential growth.

Couple the subtracted local kinetic and mass operator minimally. Its point scalar vertex has $A=1,D=-1$, obtained from the symmetrized product of incoming and outgoing momenta minus the metric trace term. Its normalized weight before redressing the pole is $-\rho$. Dividing by the new pole slope relative to $N$ gives

$$
A_\rho=\frac{A-\rho}{1-\rho},\qquad D_\rho=\frac{D+\rho}{1-\rho}.
$$

Only the massive branch is used to calculate those formal responses. Both signs of $D_\rho(0)$ survive. An unstable theory can pass an elastic balance test on that branch. Conversely, the absence of an extra negative pole tests only this channel.

## Resolve the pressure and check its moment

Use the spatial trace per dimension divided by $2E$ in the Breit frame. At resolution $\sigma=24$ the circularly averaged pressure is

$$
p(r)=\int_0^\infty\frac{Q\,dQ}{2\pi}J_0(Qr)
e^{-\sigma^2 Q^2/2}\frac{-Q^2D_\rho(Q)}{8E}.
$$

The constant and quadratic terms of its Fourier transform imply

$$
\int d^2r\,p=0,\qquad 2M\int d^2r\,r^2p=D_\rho(0).
$$

The Gaussian preserves both relations because the unsmeared constant term vanishes. Removing the binding insertion changes the first integral to $-L(S)/[2MN(1-\rho)]$. The [finite disks](runs.md) test both statements. The von Laue sum is necessary for a conserved localized static stress. Extra hypotheses about local normal forces or the definition of the stress enter stronger stability claims. See [Polyakov and Schweitzer](https://arxiv.org/abs/1805.06596) and the [hydrogen counterexample](https://arxiv.org/abs/2309.10994). A resolved Breit distribution is a specified matrix-element construction, with no detector or unique relativistic density assumed.
