# Eight more physical readings

[Registered design](internal-plan.md) · [Derivation of the single pointer](derivation.md) · [Guided pair](internal.py) · [Trial code](internal_study.py)

## Why the trace can return

In an axial measurement the coupling to a spring must return to zero. Its spatial derivative integrates to zero. Each oscillator contributes a two by two block to the work form with zero trace. For instance, moving along an axial track cannot measure a single mode's phase-independent energy at first order.

A transverse force has a different constraint. Write its potential as $-h(y) Q^TD(u)Q/2$ with the same bounded odd $h$ as [before](derivation.md). For zero transverse input, the local restoring stiffness is initially unmodified. At nominal forward speed, the leading transverse impulse multiplied by that speed is $x^TAx/2$ where $A=\int F_1^T D F_1\,du$. This time $D$ itself must switch off at entry and exit. It need not integrate to zero. A nonzero mean can coexist with both endpoints off.

For the desired diagonal block $\begin{pmatrix}a&b\\b&d\end{pmatrix}$ use
$$
\int D_{jj}=a+d,\qquad
\int D_{jj}\cos(4\pi j u)=a-d,\qquad
\int D_{jj}\sin(4\pi j u)=2b .
$$
All integrals run from zero to one. The first equation follows from $\cos^2+\sin^2=1$. The last two follow by taking the difference of the squares and their cross product. Other entries use the [previous two frequencies](../synthesis.md). Start with a constant $a+d$ and solve for the remaining harmonics. This constant contributes $a+d$ to the endpoint value and to the first duration derivative of the nonzero complex moment, since $\int_0^1 2\pi i n u\exp(2\pi i n u)\,du=1$ for nonzero integer $n$. Subtract these contributions from the right-hand sides. The [full rank proof](derivation.md) applies unchanged.

Thus **every symmetric quadratic form in the 16 released coordinates** occurs as a first variation, subject to sufficiently small gain for stability. The eight additions are independent mode energies. No claim concerns arbitrary nonlinear functions, finite gain at arbitrary amplitude or reconstruction of the entire state from one number. In the actual tests the same stationary profile is used for every input of a given design.

## Rejecting common transverse motion

Let two equal parts of mass $M/2$ share a longitudinal coordinate $s$ through a frictionless guide. Let $Y=(z_1+z_2)/(2\ell)$ and $y=(z_1-z_2)/(2\ell)$ for the lateral coordinates. Use $y$ in the interaction. The two transverse momenta conjugate to $Y,y$ are $\ell(p_1+p_2)$ and $\ell(p_1-p_2)$. In laboratory time the kinetic energy is

$$
K=\frac{M}{2}\left(\dot s^2+\ell^2\dot Y^2+\ell^2\dot y^2\right).
$$

The interaction is independent of $Y$. Consequently the sum of the two lateral momenta is conserved. The relative coordinate obeys exactly the [single-pointer equations](derivation.md), including back reaction. A common shift of both transverse velocities at fixed forward velocity changes only the free centre coordinate and its momentum. It cannot change the measured difference, even at finite coupling. This follows from the specified symmetry of the apparatus. It presumes uniform access to the anchored spring field over the transverse excursion.

In [the time solver](internal.py) the forces on the two parts are equal and opposite in the transverse direction. Their sum cancels before the internal meter sees them. In [the position solver](pointer.py) only the internal mode needs to be evolved. Both use the same local spring interaction. The meter rounds $v_0(p_1-p_2)$ once, with $v_0$ the nominal forward speed. A tilt at fixed total energy also changes the forward speed by the cosine of the angle. A relative velocity error changes the record directly. These preparations test different statements.

The internal mode starts at rest with equal lateral positions. No previous momentum is subtracted at the output. The guide, uniform common translation, nominal calibration, signal release, two moving parts and signed difference meter are supplied. Costs of preparation and resetting the apparatus for another passage are open. Either outgoing part can later meet another object. Ignoring the centre coordinate is justified for this isolated relative reading only.
