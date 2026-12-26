# Can an actual material rearrangement sustain the cancellation?

[Overview](README.md) · [Carrier](source.md) · [Prediction](flow.md) · [Finite flow](flow.py) · [Records](redistribution.json)

## The obstacle for a rigid shell

The linearized normal mode cancels an outgoing wave. At finite amplitude a rigid translation produces a new spatial profile at twice the frequency. Take displacement $A\cos\omega t+A^2\Re(\alpha e^{-2i\omega t})$. The Taylor expansion of $g(r-X)/r$ gives the second harmonic per $A^2$,

$$
 \alpha h_1+h_2/4,\qquad h_1=-g'/r,\quad h_2=g''/r .
$$

Write $F_j(k)=\int h_j(r)r\operatorname{sinc}(kr)\,dr$. For each open mode at $2\omega$ define $d_\mu=\beta_\mu(2\omega)k_\mu/2$. Minimize the outgoing power coefficient

$$
 \sum_\mu d_\mu|\alpha F_1(k_\mu)+F_2(k_\mu)/4|^2
$$

over arbitrary complex $\alpha$. The minimum is attained at the real value $-\sum d F_1F_2/(4\sum d F_1^2)$. It is positive whenever the two weighted vectors are linearly independent. One mechanical harmonic cannot represent two different required displacements. The power contribution is the coefficient times $A^4$.

In the [original calculation](zeros.json) at radius 8 every case has a positive minimum. It ranges from $2.4390\times10^{-8}$ to $6.4993\times10^{-7}$. In the local unrestricted upper-source example the optimum is −0.002687, whereas cancelling the common component alone requires −0.062985. At radius 12 with shared scales, only the common channel opens at $2\omega$. One harmonic suffices there. The result is a restriction on translation with number sourcing. Other quadratic terms, in particular kinetic and support energy, can change the amplitudes.

## An exact change of density at finite amplitude

Keep the original profile $g=C_6(1-y^2)^6$ for the current, but take $P=C_5(1-y^2)^5$ for the equilibrium density, with $y=(r-a)/2$ on the same support. Both integrate to one. Choose

$$
 \rho=P-Xg'=P(1+6.5Xy),\qquad j=\dot Xg,\qquad g/P=\tfrac{13}{12}(1-y^2).
$$

This changes which material points move together. The number equation $\partial_t\rho+\partial_r j=0$ holds locally, with no flux through either edge. The first moment shifts by $X$. For $|X|<2/13$ the density stays positive in the interior. Amplitude 0.18 fails this test. The physical velocity $v=j/\rho$ remains finite and vanishes at both edges. At the largest tested amplitude 0.10 the sampled speed stays below 0.0612 in units of wave speed. For every sinusoidal motion the number profile is exactly monochromatic about the new equilibrium. It has the same first derivative as the translating shell and zero number harmonic at $2\omega$.

Giving the source this motion for free would hide a mechanical assumption. Its nonrelativistic kinetic energy is $I(X)\dot X^2/2$ with

$$
 I(X)=M_s\int\frac{g^2}{P-Xg'}\,dr .
$$

Combining the two halves of the layer replaces the denominator factor $1+6.5Xy$ by $1-(6.5Xy)^2$ in the reciprocal average. Thus $I$ increases strictly with $|X|$. In the exact normal field the matter equation reads

$$
 I(X)\ddot X+\tfrac12 I'(X)\dot X^2+V'(X)=S X,\qquad S=\Re S(\omega).
$$

A sinusoid of amplitude $A$ would require
$V'(X)=S X+\omega^2[I(X)X-I'(X)(A^2-X^2)/2]$.
Two different amplitudes require different forces wherever their ranges overlap and $I'\ne0$. This excludes a single potential for the whole family at that frequency with this kinetic term. It leaves velocity-dependent forces and additional coordinates open.

## A constructive support and its price

Choose a fixed range $|X|\le0.12$. Prescribe a total inertia per radius and a complementary support contribution

$$
 C(r)=\frac{M_s g^2}{P-0.12|g'|},\qquad
 C_{\rm support}(r,X)=C(r)-\frac{M_s g^2}{P-Xg'} .
$$

The second quantity is nonnegative on the whole range. It can be represented at the level of a one-coordinate kinetic energy by a constrained auxiliary mass with path derivative proportional to its square root. This is a specified constraint, with no local mechanism supplied to enforce it. Write $M_C=\int C$. Choose $K=\omega^2 M_C+S$ once per specimen. The nonlinear inertia terms then cancel identically in the sum of material and support actions. With the correlated field data of the [carrier calculation](source.md), every allowed amplitude is an exact sinusoid for this number-coupled action. Integrating the field equation by parts gives total perturbation energy $(M_C+Z)\omega^2 A^2/2$ including the coupling. Rest energies and preload are subtracted.

The [tests](redistribution.json) compare radii 8 and 12, two kernels, two field restrictions, two emitter states and amplitudes 0.01, 0.05 and 0.10. The extra support raises the inertia over $I(0)$ by **20.49%**. The largest relative energy variation is below $9.1\times10^{-16}$ and the largest force residual with support below $2.1\times10^{-17}$. For the upper local free source at radius 8 the unsupported force residual grows from $7.84\times10^{-7}$ to $8.42\times10^{-4}$. The 128-phase Fourier measurement separates the zero second harmonic of the affine flow from the finite one of the rigid control. Both use the same material number and gain.

## Test the binding and storage principle on the support itself

A universal source must also account for energy held by its own apparatus. As a diagnostic let the common field couple to the local mechanical energy as well. At leading order in field gain and quadratic order in amplitude, distribute the spring energy by a normalized weight $w(r)$. Use the same oscillation and inertia. The mechanical energy density and its second-harmonic transform per $A^2$ are

$$
 e=\tfrac12 C\dot X^2+\tfrac12\omega^2 M_C w X^2,\qquad
 H_2=\tfrac{\omega^2}4\int\operatorname{sinc}(2\omega r)[M_C w-C]\,dr .
$$

For either weight the integral of the oscillating energy density is zero. At finite propagation speed the spatial transform matters. Co-locating the energy with inertia, $w=C/M_C$, gives $H_2=0$ pointwise in the integrand. Taking $w=P$ instead gives −0.00003090 to −0.00003093 at radius 8 and approximately −0.00000661 at 12. These are signed source amplitudes before propagation and gain. The two quadratures agree to the reported precision.

The continuity equation fixes an outward energy current
$J_E(r)=\omega^2 X\dot X\int_{a-2}^r(C-M_C w)\,ds$.
It vanishes at both boundaries. Maximizing $|J_E|/e$ over phase yields
$\omega|\int_{a-2}^r(C-M_Cw)\,ds|/\sqrt{C M_C w}$.
For $P$ storage the sampled maxima are 0.05270 or less at 8 and 0.03505 or less at 12. This tests the required current on a grid. It supplies neither an elastic propagation law nor a stress tensor.

The actual spring includes the reaction $S$. Its additional coefficient at co-located storage is $S\int w\operatorname{sinc}(2\omega r)\,dr/4$, recorded separately. It contributes at the next order in field gain, where the interaction and field energy must also be varied. A stable completion must derive those vertices, the origin of the complementary inertia and the energy transport together. A leading-order cancellation alone cannot establish that completion.
