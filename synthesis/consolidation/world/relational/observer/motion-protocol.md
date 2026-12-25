# Can energy be blind while motion reveals all eighteen histories?

**Relative Infinity™ · 25 December 2026 · Follow-up after [aligned controls](observer-phase.json), [orientation search](observer-alignment.json) and [frequency mismatch](observer-drift.json)**

The detuned runs showed some reversals. The following matched-frequency test and the optimized-angle trajectories have yet to run. Use the same point particles, carrier slots, contact order, random seed, gains, read cut rules and Hamiltonian as in the [departing blank protocol](phase-protocol.md). No incoming modes are changed after launch.

## Preserve both oscillator actions

Return to equal frequencies. Keep orientation $\alpha=4°$ and replace the initial reference $-u_\alpha$ with $i u_\alpha$ where $u_\alpha=(\cos\alpha,\sin\alpha)$. A common free phase is removed. This quarter-cycle shift is a change in relative complex phase, distinct from rotating the two real components.

The incoming blank is real and has unit action. The inner product of its vector and the reference is purely imaginary. Real orthogonal exchange therefore preserves both individual mode norms throughout contact. Predict reference energy **one for every history at every time**, including the zero versus nine comparison. Rotating both inputs by a common phase still has no effect.

For separation $r=x_{\rm blank}-x_{\rm ref}$ and blank momentum $p$ the centre of mass is fixed. The conserved exchange generator is $G=\pi\cos(\theta-\alpha)$ for written amplitude angle $\theta$. The relative Hamiltonian and speed are

$$
p^2+G\cos^2(\pi r/2)=1,\qquad \dot r=2p \quad (|r|<1).
$$

For $G<1$ the particles cross. For $G>1$ they turn back. At equality the limiting time diverges. Preserve any such case. Predict reflection for zero nominal writes and transmission for nine. Both outgoing kinetic energies equal their initial values after separation. Momentum can reverse and interaction energy need not vanish during contact.

## A single signed position

Integrating from entry at $r=-1$ to exit at $r=\pm1$ gives the duration

$$
T(G)=\begin{cases}
2K(G)/\pi &G<1,\\
2K(1/G)/(\pi\sqrt G)&G>1.
\end{cases}
$$

Here $K$ is the complete elliptic integral with parameter, not modulus. The return branch follows by substituting $\sin(\pi(r+1)/2)=\sin v/\sqrt G$. With the same initial world, take one reference position relative to the known initial centre of the blank and reference, eight time units after the nominal entry time. The initial centre is $X=8$ and entry is at $B+7.5$ for zero extra wait. The predicted coordinate $x_{\rm ref}-X$ is $-(8.5-T)$ for transmission and $+(8.5-T)$ for reflection. It is an external read of a physical coordinate with a specified spatial reference and time gate. No onboard position meter or time standard has been added.

Expect all eighteen position intervals to be disjoint even at ±1% writing action and ±0.0005 position error. Check the full angular intervals for threshold crossings, completion before the read cut and both branch directions. A conservative derivative floor in absolute value is $1/[4(1+\pi)^{3/2}]$ for transmission by differentiating the integral. The reflection floor is $1/(2\pi^{3/2})$. Multiply by $\pi$ times the smallest earlier robust energy gap for same-branch states. Different branches finish on opposite sides if the time bound holds.

Run n = 0 through 18 with nominal, high, low and independently perturbed gains. Repeat the nominal runs with the blank-to-reference exchange absent. Require energy invariance of each mode **pair** to $10^{-8}$ during that exchange, full energy and momentum limits as before and signed outgoing momentum and position errors below $10^{-4}$. Require position and momentum refinement changes below $10^{-4}$. Start at 128 and 256 steps per unit, double up to 4096 if needed and retain all failures. Compare directly with the integral, never advance with the analytic answer. Score closed read-error intervals separately from numerical agreement.

## Two different optimization objectives

Test the newly selected directions on the original real, matched-frequency reference. These selections followed the analytic interval search. They are model checks with no independent measurement involved.

* At 163.9615157° predict the smallest robust energy gap near 0.026012356. Require agreement within $10^{-7}$ and all 18 histories separated at ±0.01.
* At 164.1905359° predict guaranteed recovery even with an additional unknown reference orientation error of ±0.77°. At ±0.78° expect overlapping intervals. Run gain and angle endpoints and check the whole arcs including interior extrema. The decoder sees only energy and the uncertainty budget. Keep miscalibration of the direction distinct from a complex phase or a frequency error.

Finally check whether the sign information disappears in the absence of an aligned reference under the stipulated equal mixture. A purely global, simultaneous phase change is always a separate symmetry. Keep preparation cost, disturbance, energy routing and timing information explicit.
