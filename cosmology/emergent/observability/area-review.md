# Optimal alignment of two freely rotating bodies

*Blinded AI-internal mathematical review. Paper-and-pencil derivation only.*

**Result.** The maximum success fraction under prescribed controls is exactly \(2/3\). Two smooth, finite-duration, nonnegative pulses attain it. Attainment requires strictly positive ensemble-averaged mechanical work. A freely recoiling controller can exceed the prescribed-control ceiling.

## 1. Universal bound

Assume positive finite inertias, a well-defined Hamiltonian evolution and a common predetermined release time. Write
\[
\mu=\frac{II_p}{I+I_p},\qquad
\theta=\phi-\psi,\qquad c=\frac{\pi}{8},\qquad b=\frac c{32}.
\]

Total angular momentum is conserved. The relative Hamiltonian is
\[
H_{\rm rel}=\frac{\mu}{2}\dot\theta^2+k(t)(1-\cos\theta).
\]

For convenient units introduce
\[
s=\frac{t}{40},\qquad z=\frac{d\theta}{ds},\qquad
a(s)=\frac{1600}{\mu}k(40s).
\]
Then \(\theta'=z,\ z'=-a(s)\sin\theta\), preserving area in \((\theta,z)\).

The initial rectangle is
\[
R=[-2c,2c]\times[-5c/4,5c/4],
\qquad |R|=10c^2.
\]

Let \(x,w\) denote angle and scaled velocity at release, and let \(y=x+3w/5\) be the angle 24 physical time units later. Free motion is linear on the angular lift. Continuous confinement is therefore equivalent to
\[
|x|\le c,\qquad |y|\le c.
\]
The continuous requirement excludes intervening full revolutions.

Writing \(\rho=5/3\), the successful release region is the parallelogram
\[
\mathcal S=\{(x,w):w=\rho(y-x),\ |x|,|y|\le c\}.
\]
Its area is \(4\rho c^2\). Liouville preservation and initial uniformity give
\[
\boxed{\Pr(\mathrm{success})\le
\frac{|\mathcal S|}{|R|}=\frac23.}
\]

This argument allows arbitrary prescribed pulse shapes and durations.

## 2. An attaining finite-pulse schedule

Choose any smooth nonnegative function \(f_\epsilon\) supported on \([0,\epsilon]\) with integral one. Set
\[
\boxed{
a(s)=f_\epsilon(s)+\frac83 f_\epsilon(s-1-\epsilon),
\qquad 0<\epsilon\le\frac1{1600}.
}
\]
Release at \(s=1+2\epsilon\).

In physical units the two integrated coupling strengths are \(\mu/40\) and \(\mu/15\), separated by exactly 40 time units of free motion. Each pulse lasts at most \(1/40\) time unit.

### Ideal-pulse calculation

Put \(\beta=8/3\) and \(e(q)=q-\sin q\). An ideal pulse of strength \(J\) changes \(z\) by \(-J\sin\theta\).

Tracing any successful state backwards through the second pulse, the free interval and the first pulse gives
\[
\begin{aligned}
h&=w+\beta\sin x,\\
u&=x-h=\beta e(x)-\rho y,\\
r&=h+\sin u=x-e(u),
\end{aligned}
\]
where \(u,r\) are the reconstructed initial coordinates.

Since \(|e(q)|\le |q|^3/6\),
\[
|u|\le\left(\rho+\frac{\beta c^2}{6}\right)c
<\frac74c,
\]
and
\[
|r|\le\left(1+\frac{(7/4)^3c^2}{6}\right)c
<\frac{23}{20}c.
\]
Thus the entire inverse image of \(\mathcal S\) lies strictly inside \(R\).

### Finite-duration certificate

During the actual backward evolution,
\[
|z|\le 2\rho c+1+\beta<5.
\]
Each pulse therefore changes the angle by at most
\[
d=5\epsilon<c/100.
\]

Using the unit Lipschitz constant of sine, the inverse second pulse introduces a velocity error at most \(\beta d\). Carrying this through the free interval and both pulse displacements bounds the initial-coordinate errors by
\[
|\Delta u|\le(2+\beta)d,\qquad
|\Delta r|\le(2+2\beta)d.
\]
Both fit within the strict margins above. Consequently the finite-pulse map still covers every point of \(\mathcal S\).

\[
\boxed{\Pr(\mathrm{success})=\frac23.}
\]

No state measurement or feedback is required.

## 3. Necessary mean mechanical work

Let \(v_i,v_f\) be the physical initial and final relative velocities. Since the coupling vanishes at both endpoints,
\[
W=\int\dot k(t)(1-\cos\theta)\,dt
=\frac{\mu}{2}(v_f^2-v_i^2).
\]

At optimum the successful region must be filled at the original uniform phase-space density. Conditional on success, \(x,y\) are independent uniforms on \([-c,c]\). Hence
\[
\mathbb E[v_f^2\mid\mathrm{success}]
=\frac{2c^2}{3\cdot24^2},
\qquad
\mathbb E[v_i^2]=\frac{b^2}{3}.
\]

Averaging over **all** initial conditions gives the exact identity
\[
\mathbb E W
=\frac{\mu}{2}\left[
\frac{37}{81}b^2+
\mathbb E\big(v_f^2\mathbf1_{\rm failure}\big)
\right].
\]
The failure set has positive area and cannot all have zero velocity. Therefore
\[
\boxed{\mathbb E W>
\frac{37}{162}\mu\left(\frac{\pi}{256}\right)^2.}
\]

A stronger geometric lower bound follows by filling the lowest available failure speeds first. Define \(q>0\) by
\[
2(2\pi-2c)q+24q^2=\frac{\pi b}{3}.
\]
The failure contribution inside the brackets is at least
\[
\frac{2}{\pi b}\int_0^q v^2(2\pi-2c+24v)\,dv.
\]
Here \(2\pi-2c+24v\) is the angular length outside the success parallelogram at positive speed \(v\).

These are necessary work bounds. The exact minimum work among dynamically attainable optimal schedules remains undetermined.

## 4. A moving controller changes the bound

A prescribed drive preserves relative phase area. An autonomous controller preserves the enlarged phase volume, allowing the controller to acquire information about the initial relative state.

In fact, the same nonnegative cosine coupling admits a counterexample to the \(2/3\) ceiling.

Consider the following dimensionless autonomous Hamiltonian with a massive slider:
\[
\mathcal H=\frac{z^2}{2}+\frac{P^2}{2M}
+a(Q)(1-\cos\theta),
\qquad (Q_i,P_i)=(0,M).
\]
Use the preceding two spatial pulses for \(a(Q)\). Take a common release time \(s_*=1+3\epsilon\), allowing a short clearance interval. For sufficiently large finite \(M\), every trajectory has cleared both pulses by release.

### First-order effect of recoil

Write \(U(q)=1-\cos q\). Along the prescribed limiting trajectory define
\[
E(s)=\frac{z(s)^2}{2}+a(s)U(\theta(s)),\qquad
D=\int_0^{s_*}(E(s)-E(0))\,ds,\qquad
L=E(s_*)-E(0).
\]

Energy conservation and \(Q'=P/M\) give
\[
Q_f=s_*-\frac{D}{M}+O(M^{-2}),\qquad
P_f=M-L+O(M^{-1}).
\]

Pulling back the full symplectic form to the initially fixed controller state yields
\[
dx\wedge dw=
\left(1-\frac{F}{M}+O(M^{-2})\right)du\wedge dr,
\qquad
F=D_uL_r-D_rL_u.
\]

The strict coverage margins persist under small perturbations. Consequently the successful initial area acquires the relative correction
\[
1+\frac{\langle F\rangle_{\mathcal S}}{M}+O(M^{-2}),
\]
where the average uses the prescribed inverse map.

### Sign of the correction

It suffices to establish a strictly positive limiting coefficient as pulse width tends to zero. In that limit,
\[
D=U(u)+\beta U(x)+\frac{h^2-r^2}{2},
\qquad L=\frac{w^2-r^2}{2}.
\]

Put
\[
S=\sin u,\quad C=\cos u,\quad
B=\beta\sin x,\quad G=\beta\cos x,\quad A=rC.
\]
Direct differentiation, using \(du\wedge dx=du\wedge dr\), gives
\[
F=-(S+B)^2+2BA+Gw(A-2S).
\]

For a short analytic sign certificate, let \(\eta=\rho y\), \(d_0=\beta e(x)\). Then \(u=d_0-\eta\) and \(w=\eta-\rho x\). Bars below denote averaging over the symmetric uniform \(\eta\) at fixed \(x\).

The preceding angle bound implies \(C>3/4\) and \(|d_0|<|x|/12\). Symmetry and monotonicity give
\[
\begin{gathered}
\overline{(S+B)^2}\le\beta^2x^2+\overline{\eta^2},\\
x\bar S\ge0,\qquad x\bar A\ge0,\qquad
\overline{\eta A}\ge0,\qquad
-\overline{\eta S}\ge\tfrac34\overline{\eta^2}.
\end{gathered}
\]
For the inequalities involving \(A\), use
\(A=x\cos u-e(u)\cos u\). The odd function \(e(u)\cos u\) is increasing and 1-Lipschitz throughout \(|u|<7c/4\), as follows by differentiation.

Since \(2B-\rho xG\) has the sign of \(x\), substitution gives
\[
\begin{aligned}
\langle F\rangle_{\mathcal S}
&\ge
\left[\left(\frac32\beta\cos c-1\right)\rho^2-\beta^2\right]
\frac{c^2}{3}\\
&=\frac{(100\cos c-89)c^2}{27}>0.
\end{aligned}
\]

For smooth pulses the coefficient converges to this limit, including its initial-state derivatives, by rescaling each pulse to a unit interval. Choose sufficiently small positive pulse width first, then sufficiently large finite controller mass. This establishes
\[
\boxed{\Pr_{\rm autonomous}(\mathrm{success})>\frac23.}
\]

The slider supplies or absorbs exactly the opposite of the rotors’ mechanical work. Its final position and momentum depend on the initial rotor state.

## 5. Scope

- The prescribed-control optimum is exact, with an explicit finite-duration attainment certificate.
- The positive work requirement applies to the prescribed-control optimum.
- An autonomous controller prepared in a fixed state and required to finish in a common fixed state restores the relative symplectic-area argument. Returning it unchanged also prevents it from supplying the required net work.
- A freely recoiling controller escapes that restriction. The counterexample establishes an improvement without determining the ultimate autonomous optimum or the cost of restoring the controller for repeated use.