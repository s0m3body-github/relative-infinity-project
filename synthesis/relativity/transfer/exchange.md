# Can an internal torque be seen before its light arrives?

[Implementation](torsion.py) · [Independent checks](test_torsion.py) · [Static limit](../motion/rotation.md) · [Run register](studies.json)

The [stationary solution](../motion/rotation.py) gives a shift of the local angular axes by summing contributions on a spatial slice. A change to this sum might seem to permit immediate detection. The experiment below specifies the angular momentum in each region and an actual comparison of two light signals. **The spin exchange can be local even when a coordinate shift is calculated from the whole slice.**

The distinction has precedent. [Katz, Lynden-Bell and Bičák](https://arxiv.org/pdf/astro-ph/9805071#page=6) distinguish the inertial axes and the light seen in a collapsing shell. [Nakamura's odd perturbations](https://arxiv.org/pdf/2110.13508#page=49) include the linearized Kerr angular momentum mode. The experiment below keeps all radii fixed and varies the spin. It is a new conditional construction. It neither solves the radial collapse problem nor tests measured emission times.

## Physical preparation

Take $G=c=1$. Time is measured at infinity. Work to first order in the spin amplitudes on a fixed spherical background. Use the alternating static clock $f=A s$, radial ruler $1/s$ and areal radius $r$, where $s^2=1-2m/r$ in a gap. Use the previously assumed rest loading, tangential support and angular work. There are $N+1$ shells, from $r=1/4$ to $1$, with $m_i=C r_i^p$ just outside each shell, a massless cavity and an exterior vacuum. The first shell has finite mass. Matter remains supported at these radii.

One contact in each gap carries a positive torsional stiffness. A latch holds an initial twist, with zero initial bulk velocities. At the initial event the latch at each preloaded contact releases according to its preset clock. No later driving or incoming torque is supplied. There is no release elsewhere. The preparation presupposes synchronized releases in the chosen coordinates. The two initial torque profiles are $\sin^4[\pi(x-l)/(h-l)]$ on $l<x<h$, zero elsewhere. Here $x=(i+1/2)/N$ is the optical position of the contact. The two intervals are $(1/2,3/4)$ and $(3/4,7/8)$. The amplitude sets the linear response unit. Neither the spring nor the trigger is inferred from astronomical data.

The exact static light time of a gap is

$$
d_i={r_{i+1}-r_i+2m_i\log\!\left(1+{r_{i+1}-r_i\over r_i-2m_i}\right)\over A_i}.
$$

Iterate the radii and loading until the range of $d_i$ is below $10^{-10}$ of its mean. A tick $\Delta$ is the largest of the gap times. The faster links wait for the tick. The spread is recorded. A material update can cross at most one contact per tick. The observation rule relays a light pulse by one contact per tick.

## One law for spin transfer and the angular work

Let $j_i$ be a shell's angular momentum and $J_i$ the angular momentum inside the next gap. Set $J_{-1}=J_N=0$ so $j_i=J_i-J_{i-1}$ and total angular momentum vanishes. A positive transmitted torque $P_i=\dot J_i$ increases the momentum on the inner side and decreases it on the outer side. This changes $J_i$ locally. No spatial prefix sum is needed for the evolution.

With $I_i$ from the static calculation and $L_i=2A_i(r_i^{-3}-r_{i+1}^{-3})$, define the positive angular energy

$$
H=\tfrac12\sum_i j_i^2/I_i+\tfrac12\sum_i L_i J_i^2+
\tfrac12\sum_i P_i^2/K_i .
$$

The last term stores the twist, with $P_i$ equal to stiffness times twist. The first two terms are the stationary angular functional evaluated on the matched solution. Writing them as $J^T D J/2$ gives

$$
(DJ)_i=j_i/I_i-j_{i+1}/I_{i+1}+L_iJ_i .
$$

The new physical assumption is that twist changes at the relative velocity of neighbouring shells including the shift of their two frames. The stationary relation $\omega_i-\omega_{i+1}=L_iJ_i$ then gives $\dot P_i=-K_i(DJ)_i$. This is a conservative near-field and material exchange. It posits no independently travelling dipole wave. Dropping the reaction term while keeping the same optical shift defines the one-way control.

The calibrated material scale $v$ sets $K_i=2v^2/[\Delta^2(1/I_i^0+1/I_{i+1}^0+L_i)]$, with $I_i^0=2\mu_i r_i^2/3$. Every loaded inertia tested is at least $I_i^0$. Keep this stiffness unchanged through the stress, bare, unloaded and one-way branches. The parameter is a fraction of the finite stability scale. The actual propagation through the loaded material depends on its inertia.

## A finite conserved update

Use $J^0=0$ and $J^{-1}=-\Delta P^0$ as the numerical initialization, with $P^0$ the preset torque. The first update gives $J^1=\Delta P^0$. The negative index is a device for initializing the recurrence. The observed pre-release state is stationary.

$$
J^{k+1}=2J^k-J^{k-1}-\Delta^2 K D J^k .
$$

Subtract successive values of the quantity below and use symmetry of $D$ to obtain exact conservation in real arithmetic.

$$
H_{k+1/2}={1\over2\Delta^2}
 (J^{k+1}-J^k)^T K^{-1}(J^{k+1}-J^k)
 +\tfrac12(J^{k+1})^T D J^k .
$$

To see positivity, write the cross term using the midpoint and the difference. It suffices that $\Delta^2\lambda_{\max}(KD)<4$. The absolute row sum is bounded by twice the diagonal, so the left side is at most $4v^2<4$. The packets retain the stability margin and sampled numerical drift. The one-way model conserves its own truncated energy. Also evaluate its error against the full energy with the reaction retained. A reduced error on refinement measures the change in the computed answer. It is not a rigorous continuum bound.

## What the two observers read

Let $a_i^k$ be a local axis angle transported along one tick and $b_i^k$ the outward angular comparison across a contact. The angular loop around one space-time cell is prescribed by

$$
a_i^k-a_{i+1}^k+b_i^{k+1}-b_i^k=\Delta L_iJ_i^k .
$$

A common radial-coordinate frame can set all $b$ to zero. Then $a_i^k=\Delta\sum_{j\ge i}L_jJ_j^k$. An independent rotation $\lambda_i^k$ of each local reference adds its forward time difference to $a$ and forward spatial difference to $b$. These cancel around the loop. The numerical check rotates all local axes and transports the actual pulse phases in the new frame.

The outer observer emits successive marks following its local axis. The pulse follows a time step and an inward comparison per contact. Thus $\phi_i^{k+1}=\phi_{i+1}^k+a_{i+1}^k-b_i^{k+1}$. Subtract the receiver's own axis advance between two received marks. The angular rate per unit inner proper time is

$$
R_{\rm in}^k=-{1\over f_0}\sum_{i=0}^{N-1} L_i J_i^{k-i}.
$$

The reverse experiment has the opposite sign, delay $N-1-i$ and outer lapse. Both are stored. The receiver has access to a relative phase change. The instantaneous comparison $-\sum L_iJ_i^k/f_0$ is kept as a coordinate diagnostic.

If the nearest initially active contact is $m$, the first nonzero current at contact $i$ cannot precede $1+\max(0,m-i)$. Its contribution reaches the inner readout no earlier than $1+m$. This gives an **exact zero before the front** under the specified schedule, independent of the number of layers. It does not imply that a real instrument detects the first nonzero response.

## Scope of the grid

Five compactness values from 0.01 to 0.38, three powers, three material scales, two initial twists and four responses give 360 cases. Each evolves for four light crossings on nine meshes from 128 to 32,768 contacts. Compare 513 common sample times. The independent phase-path check uses the two coarsest meshes. The finer meshes use the equivalent delayed sum. The two-node oscillator, static reconstruction, reference rotations and support checks are in the tests.

The loading, boost, elastic response and loop normalization remain physical assumptions. The positive energy is quadratic in perturbation amplitude. Changes of the spherical mass profile from that energy are outside the first-order propagation tested here. A moving source with nonzero radial stress and the two freely radiating shear components still requires a common dynamical derivation. No experimental parity credit is assigned by this construction.
