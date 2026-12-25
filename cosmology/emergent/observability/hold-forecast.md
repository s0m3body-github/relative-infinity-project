# Can a finite reference reach its retention bound?

**Relative Infinity™ · 25 December 2026 UTC**

Martin Hajduch proposed the retention target, two-pulse test, work floor and moving controller. The additional technical note and the specific pulse parameters have not reached this workspace at registration. We specify a separately constructed finite schedule. Agreement of its waiting time with a proposed control cannot establish that the schedule is the same. OpenAI Codex contributed to the design and derivation. No rotor-retention or moving-controller trials have been run.

## Continuous target

Use the Hamiltonian
$$
H=\ell^2/(2I)+m^2/(2I_p)+\kappa(t)(1-\cos(\phi-\psi)).
$$
Set $I=I_p=2$, reduced inertia $\mu=1$, and zero total angular momentum. The independent starting differences $\theta=\phi-\psi$ and $v=\dot\theta$ are uniform over $[-D,D]$ and $[-V,V]$ with $D=\pi/4,\ V=\pi/256$. Success means the shortest angular distance stays at most $w=\pi/8$ for **every** time in the 24 units after release. Wrap once at release and check both endpoints on the same lift. Do not count full turns as holds.

Predict the following for an externally set protocol, with no attempt to select or reject initial states.

| Control | Retention fraction |
|---|---:|
| Release now | $13/32$ |
| Coast for $42.25$ before release | $13/32-(3r/4-1)^2/(6r)$, $r=42.25/24$ |
| $\kappa/\mu=1/5$ for $1/8$, zero for 42, then $8/15$ for $1/8$ | $2/3$ |

Both pulses are rectangular. Use the actual sine torque during both. After the second pulse $\kappa=0$. Count signed net mechanical work from every switch and compare against $(\mu/2)\Delta(v^2)$ including all failures. The ensemble mean at maximum retention must be at least $(37/288)\mu(w/T)^2$, $T=24$.

**Why these targets might be possible.** In $x=\theta/w$, $z=vT/w$ the input has half-widths 2 and $3/4$. The hold set has $|x|\le1$, $|x+z|\le1$. Area conservation limits its fraction to $2/3$. At equality the entire hold set is filled up to a null set. Its mean squared $z$ is $2/3$. Even assigning zero final speed to every failure gives the stated floor. Also test a stronger necessary floor obtained by packing the remaining area into the lowest available absolute velocities *outside* that set on the periodic cylinder. With $a=\sqrt{198}-14$, the additional dimensionless term is $(28a^3/3+a^4/2)/12$. These are necessary bounds, not asserted optimal work.

The inverse map of the proposed pulses should put the hold set inside the starting rectangle. In normalized time the kicks have integrated strengths $3/5$ and $8/5$, widths $1/192$, separated by $7/4$. Check the continuous argument separately from grid sampling. Include the four corners and the entire boundary grid in the inverse check. Failure of containment would challenge attainment for this schedule.

## Moving controller and reuse

Replace the clock by a coordinate $y$ with momentum $P$ and kinetic energy $P^2/(2M)$. The coupling has the same two heights over lengths $1/8$ separated by 42. Launch at unit speed with $M=2E$ for $E=0.03,4,64$. Treat each potential step by exact conversion between controller kinetic and interaction energy with continuous angular state. Inside a region the controller coasts while the two rotors interact. Account for all delays. At a barrier with insufficient kinetic energy reflect and end this attempt. Count it as unsuccessful. Report a transit exceeding 8 time units in a single active region separately as censored and count it as unsuccessful in the conservative score.

Test whether the $E=64$ fraction lies within 0.01 of timed performance, and predict some failures to enter at $E=0.03$. The two-dimensional area bound does not automatically govern the projected map at a state-dependent exit time. No quota of successful repetitions is assumed.

Explore 16 repeated pairs of regions at $E=0.03,4$, with free length 25 between pairs. Carry forward the source and apparatus angular states, controller momentum, position and elapsed time. Count the initial track as a finite resource. Retain all blocked cases in later denominators. Stop a trajectory if there is less than 24 free time before the next pair. Compare to repeated external pulses and no intervention over matched nominal times. Track relative alignment, hold, work, travel time and remaining kinetic energy. A common half-turn of both rotors must leave all these relative results invariant. Test the actual oscillator separately before assigning sign information to this preparation.

## Decisions and uncertainty

Use midpoint grids of 128, 256, 512 and 1024 per dimension for the first cycle, with at least two grids for repetition. Use fourth-order Runge–Kutta and a separately coded symmetric drift/kick integration with step refinement. Use interval boundaries for the piecewise interaction and avoid sampling only at the end of the hold. Require first-cycle timed and control fractions within 0.002 of the analytical values at 1024, with changes from 512 and across methods below 0.002. Require the timed work mean above both floors and agreement of switch and kinetic work within $10^{-7}$ on refined runs. Check total angular momentum and controller-plus-rotor energy during passage at the same tolerance on the fine first-cycle solver. Report any failed checks, boundary sensitivity and stalled or censored trajectories. The grids provide numerical corroboration only. The physical rotor, controller track, switch and clock assumptions require independent study.
