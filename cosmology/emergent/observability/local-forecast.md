# Can a detector made of the same material as the actuator read a hidden preparation?

**Relative Infinity™ · Active Observability · 25 December 2026 UTC**

Prospective numerical test for the Local Interaction Consistency Challenge. A row of identical oscillators is initially displaced on the left. A wave carries the disturbance past a material clock. Can an oscillator on the right tell which of two initially identical clock readings it came from? No control is changed after release.

This is a candidate one-dimensional Hamiltonian in dimensionless units. The [earlier pulse](pulse-forecast.md) was imposed, with direct access to two complex ports. Here the detector only has its own displacement and velocity. OpenAI Codex contributed to the design and separate implementations. The numerical predictions below are untested at registration. External review and physical calibration remain open.

## One law

Take the [two-component matter wave](hidden-state.md), a real field $f$ with momentum $\pi$, and real oscillators $q$ with momenta $s$. Use $i u_t=\delta H/\delta u^\dagger$ and likewise for $v$, and the ordinary real canonical equations. Put $J_2=|u_2|^2-|v_2|^2$ and $R=i(u^\dagger v-v^\dagger u)$. Integrate this density over the periodic line.

$$
\begin{aligned}
\mathcal H={}&\operatorname{Im}(u^\dagger u_x-v^\dagger v_x)
+2\operatorname{Re}(u^\dagger v)-\|u\|^2\|v\|^2-\lambda J_2^2/2\\
&+g f^2 R +(\pi^2+f_x^2+\Omega^2 f^2+s^2+\omega^2q^2)/2+k f q .
\end{aligned}
$$

Use $\lambda=1/3,\ g=1/2,\ k=1,\ \Omega=3/2,\ \omega=1$. At $t=0$ set $f=\pi=s=0$ and $q=3\cos^8(\pi(x+1.5)/2)$ on $|x+1.5|\le1$, zero elsewhere. In the cosine, $\pi$ is the circle constant. Prepare $(u,v)=c(W,\bar W)$ with the [resting profile](forecast.md) at angle 0.85, $c=(1-p-ih,p+ih)$ and $h=\pm\sqrt{p(1-p)}$. Compare $p=1$ minus $p=0$. The unknown is in the initial state. No species label or external field record is available to the detector.

## Observations and predictions

Sample every $1/8$ from 0 to 6. The detector stores $(q,s)$ at $x=1$ at the sampling event. Repeated trials can provide different times. We do not model amplification, permanent memory or the cost of copying its state.

1. The detector stays quiet through time 1 (absolute tolerance $10^{-8}$). The front needs at least 1.5 time units. At some sample from 2 through 6, the largest absolute difference in either detector coordinate will exceed twice a per-coordinate error of $10^{-6}$, after numerical allowance. The sampled record would then distinguish two states. Record the first qualifying sample and the signed contrast at the strongest sample. A common prediction suffices at equality.
2. On the same late samples predict a separation exceeding $2\,10^{-6}$ for each of the charge centroid and the clock phase, assessed separately. The clock reads the negative unwrapped change in argument of $\sum_j(u_j+v_j)$ at zero. Reject a clock comparison if its amplitude drops below 0.05 or successive sampled phase steps reach $\pi/2$. These are model diagnostics outside the detector's input.
3. Reverse the initial actuator displacement at $p=1$. The signed detector trace must reverse, while the clock and centroid stay fixed. With zero initial displacement the resting solution must persist. With $\lambda=0$ at $p=1$ recover the $p=0$ readings. The two signs of $h$ at $p=1/2$ must give identical detector and centroid records, even with perfect resolution. Component phase symmetry protects them. Test these equalities to $10^{-7}$, with no equality forecast for their coherent clock phases.
4. Delete just the term $-2gfR$ from $\pi_t$ at both endpoints. Predict identical detector traces to $10^{-10}$, despite different motion, and a summed energy drift over $10^{-5}$ for at least one preparation. This deliberate one-way control tests the accounting. It is not a second closed model.

## Conservation and resolution

Check charge, energy and the integrated translation momentum $\operatorname{Im}(u^\dagger u_x+v^\dagger v_x)-\pi f_x-s q_x$. Compare the matter momentum change with the integrated force $-\int R\,\partial_x(g f^2)\,dx$. At the actuator centre and detector compare the change of bare oscillator energy with the integral of $-ksf$. As a separate fixed-position check, use only the two eigenvalues $\pm g f^2$ of the drive term. At zero compare the spatial derivative of integrated splitting with the integral of $4g f f_x$. These branches do not describe the whole moving wave. Use composite Simpson integration at solver time steps. Require absolute defects below $10^{-6}$ for both finest primary solutions of each preparation at all sample times.

Use Fourier derivatives and a separately written sixth-order centred difference evolution with direct second derivative. Both use fourth-order Runge–Kutta on $[-24,24)$ at 32, 64 and 128 cells per unit length, two steps per cell. Repeat the main pair with Fourier at 64 with four steps per cell and separately at half-width 40 with two. For each primary contrast, use Fourier 128 as the centre. Allow four times the largest absolute difference from difference-method 128, both nominal 64s and both additional 64s over the whole trace, plus $10^{-10}$. Require the 64-to-128 change in each method to be smaller than its 32-to-64 change or below $10^{-9}$. Require both finest methods to pass the early silence and clock gates. A threshold inside the allowance is unresolved. Retain every failed or lost run.

Repeat the symmetry and quiet controls in both methods at 64 and 128. Use Fourier 64 and 128 for the one-way control. Also explore the prescribed-drive limit without a new success criterion. At both endpoints divide $g$ by 4, 16 and 64 while multiplying the initial actuator displacement by 2, 4 and 8 respectively. Compare rescaled field records, energy and motion with the one-way solution at the same two Fourier grids. The price of this limit is increasing initial energy.

These tests can separate reciprocal coupling from the specified omission. They cannot establish a universal measurement cost, an extra dimension, new gravity or a difference from conventional Hamiltonian dynamics.
