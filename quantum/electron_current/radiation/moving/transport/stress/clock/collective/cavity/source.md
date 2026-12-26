# A normal mode with a moving interior field and a quiet exterior

[Overview](README.md) · [Prediction](protocol.md) · [Geometry](cavity.py) · [Evolution](recoil.py) · [Changing the flow](support.md) · [Reading a clock](clock.md)

In the [earlier switch](../signals/operation.md) the number source changed with a prescribed function of time. A different experiment keeps the same material present throughout. Push a spherical layer away from equilibrium and let its own disturbance react on it. A useful test is whether the motion can continue without radiating. A detector can then encounter an oscillating field in one place and see almost nothing in another.

This uses the familiar connection between [nonradiating sources and their spatial transform](https://arxiv.org/abs/2309.01058) and [trapped modes of an extended emitter](https://arxiv.org/abs/1911.13028). Here a finite mechanical coordinate, a massless scalar and several massive fields share the same source shape. The conditions for a normal mode can be written down before evolving the material.

## Source and reaction

Use the [two previous three-species kernels](../scales.md), lightest emitting level $s=0$ or $1$, local or internal transfer, free or shared scale fields. The instantaneous internal kernel still has its moving dispersion discrepancy. Work in laboratory time, $c=\hbar=1$, at zero center momentum of the bound levels. The outer medium has three spatial dimensions. Denote the scalar mode masses by $\mu$, the material energy derivatives projected onto their normalized eigenvectors by $c_{i\mu}$, and the emitter mass by $M_s$. Keep the unsplit 0.98 calibration, 0.01 conversion and gain $\gamma=0.001$. Write $\beta_\mu=7\gamma c_{s\mu}^2$. No measured gravitational strength is inferred.

Use radial **number per radius** $g=C_6(1-y^2)^6$ for $|y|<1$, $y=(r-a)/2$, and zero elsewhere. The normalization is $C_n=1/[2\,\mathrm B(1/2,n+1)]$. The physical volume density is $g/(4\pi r^2)$. Under an infinitesimal outward translation $X$ the change in radial number is $-g' X$ and its integral is zero. Define $h=-g'/r$, $L_\mu=-\partial_r^2+\mu^2$. In perturbations about a supported steady state take

$$
 \ddot u_\mu+L_\mu u_\mu=hX,\qquad
 M_s\ddot X+KX=\sum_\mu\beta_\mu\int_0^\infty h u_\mu\,dr .
$$

The origin is Dirichlet. Each $u$ is a radial variable. The physical energy shift of level $i$ at $r$ is $-7\gamma\sum_\mu c_{s\mu}c_{i\mu}u_\mu/r$. Both the driving and receiving vertices include binding. No extra clock response is specified. The spring includes the preload and local stiffness about the chosen equilibrium. It represents a single collective radial coordinate. The shell's vector momentum vanishes by symmetry. Its radial inertia and reaction are dynamical. No finite-speed theory of its elastic support has been derived.

Multiplying by the velocities gives the conserved quadratic energy

$$
 E=\tfrac12 M_s\dot X^2+\tfrac12 K X^2+
 \sum_\mu \beta_\mu\left[\tfrac12\int(\dot u_\mu^2+u_\mu'^2+\mu^2 u_\mu^2)\,dr
 -X\int h u_\mu\,dr\right].
$$

Completing the square in the fields requires $K>S(0)$ for a positive relaxed spring, where $S$ is the reaction defined below. This tests the linear system. It cannot certify a nonlinear material vacuum.

## Which disturbances get out?

For time dependence $e^{-i\omega t}$ put $k_\mu=\sqrt{\omega^2-\mu^2}$ with nonnegative imaginary part. The regular outgoing solution per unit displacement is

$$
 U_\mu(r)=\int\frac{\sin(k_\mu r_<)}{k_\mu}e^{ik_\mu r_>}h(s)\,ds,
 \quad r_<=\min(r,s),\quad r_>=\max(r,s).
$$

Use the continuous zero-wavenumber limit. In the static common field $U(r)=r\int h$ inside the cavity and $U(r)=\int s h(s)\,ds=0$ outside. Thus the interior potential changes with no static force there. In the time dependent problem even the interior force can change.

In an open channel the exterior outgoing amplitude is

$$
 F_1(k)=\int h(r)\frac{\sin(kr)}{k}\,dr
       =\int g(r)\partial_r\operatorname{sinc}(kr)\,dr,\qquad
 \operatorname{sinc}(z)=\sin(z)/z .
$$

The reaction per displacement is $S(\omega)=\sum_\mu\beta_\mu\int h U_\mu$. The imaginary part of the Green kernel is the product of two sines divided by $k$. Consequently the mean outgoing power per squared amplitude equals

$$
 \frac{\omega}{2}\Im S(\omega)
 =\sum_{\mu<\omega}\frac{\beta_\mu\omega k_\mu}{2}|F_1(k_\mu)|^2 .
$$

Every coupled open channel has to vanish individually. Cancellation between different fields in a chosen clock observable is insufficient. A closed channel has an exponential tail that can still operate a nearby clock.

**Why this is the first positive zero.** Let $z=r-a$, with expectation taken under the even profile $g$. Then $\mathbb E z^2=4/15$. Differentiating $kF_1$ and using symmetry gives

$$
 (kF_1)'=-k\sin(ka)\,\mathbb E\cos(kz).
$$

For $0\le k\le 6/a$ and $a\ge6$ the last factor is at least $1-k^2\mathbb E z^2/2>0$. Hence $kF_1$ decreases from zero up to $\pi/a$ and then increases through the end of the bracket. At $k=3\pi/(2a)$ pair the points $a\pm z$ in the form factor to get

$$
 F_1(k)=\mathbb E\left[\frac{-z\sin(kz)}{a^2-z^2}
 +\frac{(a^2+z^2)\cos(kz)}{k(a^2-z^2)^2}\right]
 \ge \frac{1-k^2(4/15)(1/2+a^2/(a^2-4))}{ka^2}>0 .
$$

Here $|kz|\le\pi/2$ and $a^2/(a^2-4)\le9/8$. Thus the [geometry calculation](zeros.json) on $[3/a,6/a]$ isolates the first positive zero. The roots below are numerical. The form factors were also checked by translating the finite profile in both directions. The first and second derivatives agree within $7.92\times10^{-12}$ at radius 12 and $2.35\times10^{-11}$ across the three radii.

| Radius | Selected angular frequency | Unrestricted channel at that frequency | Shared channel |
|---:|---:|---|---|
| 6 | 0.7546463551 | A massive wave escapes | Only the common channel opens |
| 8 | 0.5640624421 | Common wave cancels | Common wave cancels |
| 12 | 0.3751501847 | Common wave cancels | Common wave cancels |

At radius 8 all massive thresholds exceed the chosen frequency. With the common outgoing coefficient zero the field has finite energy. Set $K=M_s\omega^2+\Re S(\omega)$. This solves the oscillator equation as well as the field equation. The smallest relaxed stiffness is 0.311688. In the upper lightest local unrestricted example, $K=0.31194352$ and the reaction is 0.0000269152. Across all eight cases the computed power coefficient at the root is below $6\times10^{-36}$, a scale set by roundoff. At either 2% detuning it exceeds $1.64\times10^{-8}$. This is a tuned bound state in the radiation continuum.

## A free kick is distinguishable from a prepared mode

Give the system energy $5\times10^{-5}$ at zero displacement. A bare kick supplies velocity to the material alone. The prepared case also supplies $\dot u_\mu=U_\mu\dot X$. Its effective inertia is $M_s+Z$ with $Z=\sum_\mu\beta_\mu\int U_\mu^2$. In the mass inner product the fraction of initial mechanical kinetic energy projected into this eigenmode is $M_s/(M_s+Z)$. It is between 0.9999228 and 0.9999439 on the fine grid. Orthogonal projection onto a normal mode is conserved as mode energy in the linear continuum. The uniform smallness of every outgoing amplitude does not follow from a large energy fraction.

The [motion archive](motion.json) contains independent launches with both material kernels and both emitting levels. For the detuning control add $M_s\omega^2(1.05^2-1)$ to the spring, using the original prepared velocities. Delete only the radial reaction in the one-way control. Compare peak magnitudes of the **common radial variable** at 30 and 2 over 128 units of time. The physical field also contains a factor $1/r$.

| Preparation | Exterior peak / interior peak at 32 cells per unit | Largest relative energy discrepancy |
|---|---:|---:|
| Prepared joint motion | $1.11\times10^{-8}$ or less | $7.84\times10^{-13}$ |
| Mechanical kick | 0.67877 | $4.81\times10^{-13}$ |
| Detuned spring | 0.22309 | $5.42\times10^{-13}$ |
| Kick without reaction | 0.67875 to 0.67877 | $1.54\times10^{-4}$ |

The free kick produces a conspicuous transient despite the large projected fraction. The first causal exterior arrival is at time 20. The numerical precursor check through time 17 is below $3\times10^{-54}$ in units of nominal displacement on the fine grid. A stencil has a wider domain of dependence than the continuum front. This early check is a numerical control. The joint launch already has nonzero massive field velocities outside at time zero. Preparing the correlated data would require its own physical history.

## Evolution and work check

[The update](recoil.py) uses a half-line truncated at 160, odd extensions at both walls, fourth-order centered second derivatives at pitches 1/8, 1/16 and 1/32 and time step $d$ half the pitch. There is no continuum return from the far boundary during the run. Write $q=(X,u_1,\ldots)$ and $L$ for the coupled restoring operator in the mass inner product $W$ with weights $M_s,\beta_\mu\Delta r$. Define $B(L)=L-d^2L^2/12$. The fourth-order Taylor recurrence is

$$
 q_{j+1}=2q_j-q_{j-1}-d^2B(L)q_j,\qquad
 q_1=d(I-d^2L/6)\dot q_0 .
$$

Self-adjointness in $W$ gives an exact discrete invariant by differencing adjacent half steps,

$$
 E_{j+1/2}=\tfrac12\|(q_{j+1}-q_j)/d\|_W^2+
 \tfrac12\langle q_{j+1},B(L)q_j\rangle_W .
$$

The archive separates the kinetic, elastic, gradient and mass, interaction and stencil terms. The discrete initial energy differs from the continuum velocity preparation. The drift uses the former. For a one-way update $F$ add the missing work $\langle q_{j+1}-q_{j-1},[B(L)-B(F)]q_j\rangle_W/2$ at each step. Accounting for it closes the finest one-way balance within $4.86\times10^{-13}$ relative at the recorded checkpoints.

At the finest pitch the prepared field differs from the predicted sinusoid by at most $1.41\times10^{-9}$ per nominal displacement across both probes. From 16 to 32 cells per unit, the maximum change among all normalized mean, force and splitting window readings is below $3.84\times10^{-6}$. The [receiver study](clock.md) checks the separate question of what part of that response an actual bit records.
