# Can the alternating exterior carry angular momentum?

**16 December 2026.** A positive work rule for neighbouring rings, combined with the pressure that supports each ring of matter, reproduces the full compactness dependence of the slowly rotating thin shell. This is a conditional mathematical benchmark. Rotating matter in the laboratory, a pulsar and an eclipsing binary test different pieces of the construction. [Calculation](rotation.py) · [Counterexamples and checks](test_rotation.py) · [Campaign and measured results](README.md)

## The physical inputs

Use the [alternating contact arrangement](../../../gravity/spherical_collapse/exchange/derivation.md) in each spherical vacuum gap in its continuum limit. Take $G=c=1$, areal radius $R$, radial ruler $B=1/s$, local clock rate $f=A s$, $s=\sqrt{1-2m/R}$. The time $t$ and orientation are fixed at infinity with $A=1$ there. Inside a shell, $A$ changes so the clock rate remains continuous. This matching postulate and a flat innermost vacuum are additional inputs. The calculation requires $2m<R$.

A material shell carries proper energy $\mu$, angular velocity $\Omega$ relative to the chosen axes per unit $t$, and a support stress. A gap exchanges angular momentum through the difference in the two neighbouring angular shifts $\omega$. A small freely carried axis inside an empty central region rotates at $\omega$ relative to infinity. The shell's local speed relative to those axes is $R\sin\theta\,(\Omega-\omega)/f$. Retain only the angular response linear in all imposed rotations. Unit angular velocities in the code specify derivatives at zero rotation. Flattening, rapid rotation and radiation reaction within this equilibrium problem are outside that approximation.

**What is assumed about material?** Add rest energy slowly at fixed radius. Let the increase of the outer mass parameter per unit of added energy be the local redshift $s_+$ relative to that gap's normalization. Hold the inner mass parameter fixed. Integrating from the empty layer gives

$$
\mu=R(s_- - s_+),\qquad m_+=m_-+s_-\mu-\mu^2/(2R).
$$

The partial derivative of $m_+$ with respect to $m_-$ at fixed $\mu,R$ is $s_+/s_-$. The product of these factors through the overlying layers gives $A$. Thus $\partial M_\infty/\partial\mu_i=f_i$ at fixed radii and other proper energies. This is one consistency check on the objective mass account and the clocks.

Assume quasistatic reversible support with no other recipient of work. With area $S=4\pi R^2$, at fixed adjacent masses,

$$
p=-\partial\mu/\partial S,\qquad
pS={\mu\over4}\left({1\over s_+s_-}-1\right).
$$

Assume a local boost of the tangential stress, as motivated by [the weak moving-matter exchange](../../../foundations/local_dynamics/contact_clock/recoil/derivation.md) and [reciprocal stress](../../../gravity/compact_binary/strong_fall/moving_shell/stress/derivation.md). This makes the tangential momentum proportional to energy density plus pressure. The angular average of $\sin^2\theta$ is $2/3$, giving

$$
I_i={2R_i^2\over3f_i}(\mu_i+p_i S_i),\qquad
\Delta J_i=I_i(\Omega_i-\omega_i).
$$

This boost and stress rule is a hypothesis about supported matter. The **bare** control drops $pS$. The **unloaded** control drops $1/f$ in $I_i$ only. Both have the same leading weak response. These layers have tangential support and no radial pressure. An isotropic stellar fluid would require an additional radial stress calculation.

## A finite angular calculation

The new vacuum postulate is quadratic work in the radial change of neighbouring angular velocities expressed as a local tangential shear $R\sin\theta\,\omega'/(B f)$. Use redshifted volume $f B R^2 dR\,d\Omega_{\rm solid}$ with normalization $1/(32\pi)$. The normalization is chosen so that the weak exterior has the previously calibrated mass-current coefficient four. The dimensionless continuation of the shear weight to strong fields is an independent choice. It does not follow uniquely from the weak calibration. After the angular integral the stationary functional for fixed rotations is

$$
W={1\over12}\int {R^4\over Bf}(\omega')^2\,dR
  +{1\over2}\sum_i I_i(\Omega_i-\omega_i)^2.
$$

In gap $i$, $Bf=A_i$ is constant. The conserved flux is $J_i=-R^4\omega'/(6A_i)$. Integration across the gap gives the exact two-end relation

$$
\omega_i-\omega_{i+1}=L_i J_i,\qquad
L_i=2A_i(R_i^{-3}-R_{i+1}^{-3}).
$$

Set $J_{\rm centre}=0$, $R_{N+1}=\infty$ and $\omega_{N+1}=0$. Varying a node gives $J_i-J_{i-1}=\Delta J_i$. The positive sum of squares has a unique minimum since the outer orientation is fixed. Two linear sweeps solve it for any number of layers. Multiplying the equations by the shift and summing yields the check

$$
\sum_i \Omega_i\Delta J_i=\sum_i I_i(\Omega_i-\omega_i)^2+\sum_i L_i J_i^2 .
$$

The tests check reciprocal torques, the loading derivative and counter-rotating layers whose exterior angular momentum vanishes while the centre still turns. This is a stationary boundary problem. It says nothing about how rapidly the field settles after a change.

## Two independent checks on the calculation

For one shell, $s_-=1,\ s_+=f$. Write $K=2I/R^3$. Then

$$
{\omega_{\rm in}\over\Omega}={K\over1+K}
={ (1-f)(1+3f)\over 1+2f}
={4x(2-x)\over(3-x)(1+x)},\qquad x={1-f\over1+f}={M\over2r_{\rm iso}} .
$$

This is [Brill and Cohen's slow-rotation result](https://doi.org/10.1103/PhysRev.143.1011), also given in [Appendix A, Eq. A56](https://www.mdpi.com/2218-1997/3/2/38). Outside, $\omega=2J/R^3$. This equality is retrospective. At $f=1/2$ the stress rule gives $5/8$, the bare control $4/7$. Both tend to $4M/(3R)$ at weak compactness. Below $f=1/5$, $pS>\mu$ for this shell. Extrapolation to a horizon would require a justification for that material.

For a separate distributed check take unit outer radius, $m(r)=Cr$, $q=C/(1-2C)$ and uniform rotation. The gap products tend to $A=r^q$ and $pS/\mu\to q/2$. For $w=1-\omega$,

$$
(r^4w'/A)'=4q(1+q/2)r^2w/A,\qquad
n(n+3-q)=4q(1+q/2).
$$

The positive root gives $w\propto r^n$, with surface shift $n/(n+3)$ after matching to the exterior. In the bare control omit $q/2$. This profile has singular central density and serves only as an analytic numerical check. For regular profiles the mass between midpoints belongs to the nearest shell. Report successive resolution differences separately from the analytic control error and from the physical modelling uncertainties.

## What remains to derive

The vacuum work, loading law, boost of supporting stresses and matter readout can coexist in this restricted problem. A time-dependent exchange must still propagate energy and angular momentum, recover the same stationary minimum and yield both the weak radiative stress and the binary delay without separately imposing them. A decisive next mathematical test is a specified change of spin at fixed total angular momentum with a finite stress carrier. The present assumptions provide no arrival time for such a signal.
