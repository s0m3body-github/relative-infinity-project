# How accurately must the carriers move?

[Fixed detector](pair.md) · [Drift plan](drift-plan.md) · [Exact speed extrema](drift.json) · [Gate perturbations](detector.json)

Keep the two initial positions independently uniform. Fix the two carrier speeds anywhere in the closed square $|v-3/4|\le r,\ |w-1|\le r$. Keep the ordinary paths, unit duration per period, final read at period 12 and every detector axis fixed. The following are lower bounds over the **entire** square on averages over the launches, rounded down. The minima in the columns can occur at different speeds.

| Radius in rings per unit time | Minimum detector sum | Minimum fidelity for all four register spins with a reference |
|---:|---:|---:|
| 0 | 1.374822 | 1 |
| 1/32768 | 1.364103 | 0.991369 |
| 1/8192 | 1.330844 | 0.966018 |
| 1/4096 | 1.283346 | 0.933858 |
| 1/2048 | 1.190496 | 0.870542 |
| 1/1024 | 1.024787 | 0.759314 |
| 1/512 | 0.752576 | 0.609269 |

At radius 1/1024 the minimum is $20219059949/19730006016$ at $(767/1024,1023/1024)$. At radius 1/512 the pair $(385/512,511/512)$ fails the detector criterion. This brackets the maximum guaranteed radius. Exact preservation of the mediating register has already been lost. The detector describes the outgoing carriers.

## Why this covers the interior

A carrier contact can pass a register gate on a disjoint body without effect. Two carrier contacts also commute. For each register spin, count intervening carrier Z factors modulo two before each of its ordinary encounters and at the end. [The implementation](drift.py) uses 316 such slots. On each launch interval the parity word is constant. Its endpoints move as $x_j-vt_j$ modulo one. Include all initial and final endpoints and each ordinary encounter. After identification there are 164 time-position pairs. The sum of their times is 6864/7.

As a quick bound, the fraction of launches whose word might change on either carrier is at most $\min(1,2r\sum t_j)$ for any one pair of perturbed velocities. The detector sum has range contained in $[-3,3]$. Debiting six times that fraction already guarantees a violation at 1/32768.

The sharper calculation solves every boundary coincidence $x_i-vt_i=x_j-vt_j$ modulo one in the velocity interval. Between successive solutions, each launch length is affine in velocity and its word is fixed. The endpoints have the same integrated limit because shrinking intervals have zero weight. There is a separate partition for each carrier. The joint launch masses are bilinear on each resulting rectangle in speed. Every extremum of a linear reading on that rectangle is attained at a vertex. The certificate evaluates all vertices with integer weights and rational comparisons, including internal intersections. It checks integer overflow before matrix multiplication. At 1/1024 this requires 20 by 3 velocity nodes. The first 1/256 square requires 102 by 7.

In a detuned trajectory the four occupation branches, with ordinary evolution factored out, have the form $I,B,A,gAB$ with $A=i^a P$, $B=i^b Q$, $g=\pm1$ and Hermitian Pauli words $P,Q$. Tracing a completely mixed register retains only equal Pauli words on the two sides. With $c(j)=\cos(\pi j/2)$ the detector sum on that rectangle is

$$2S=(1-g)\big([P=I]c(a)+[Q=I]c(b)\big)
      +[P=Q]\big(c(a-b)-g c(a+b)\big).$$

The complete-register entanglement fidelity is $(1+[P=I]+[Q=I]+[P=Q])/4$. Keeping just the first letters gives the analogous fidelity for spin 0. Separately propagating the combined branch and contracting the four matrices checks the sign formula. Finite vertices suffice here because the spin gates have no dependence on elapsed time between collisions.

## Gate errors are a different experiment

Restore the exact ideal speeds. Perturb the two carrier controlled phases by the same angle $\delta$, keeping occupation conserved. A separate calibrated detector applies the inverse local phase $N_i\delta/2$ for the known number of contacts on that carrier. This assumes independent knowledge of the common error. It changes no interaction and has no access to the launch position.

| Added phase, radians | Original detector | Calibrated detector | Full register fidelity |
|---:|---:|---:|---:|
| 0.01 | 1.229451 | 1.369983 | 0.996198 |
| 0.02 | 0.851923 | 1.355618 | 0.984961 |
| 0.05 | −0.336190 | 1.261205 | 0.912836 |

The [signed grid](detector.json) includes the opposite offsets. Separately adding +0.05 radians to each ordinary X turn yields 0.982276 on the original detector and 0.743660 full-register fidelity. Neither gate sweep bounds simultaneous speed drift, detector uncertainty and interaction error.
