# Every carrier speed, including irrational ones

[Question](README.md) · [Earlier geometry](../../ring.md) · [All-speed search](speed.py) · [Rational trajectories](motion.py) · [Results](motion.json) · [Five-spin controls](probe.json)

## Which launches work?

Give the extra spin E a constant speed $v$ and initial position $y$ modulo 1. Its controls are the physical occupation projectors of E. Every E crossing is CZ. E has no internal turn. The four original bodies undergo their [ordinary collisions](return.md). The geometry is unaffected by spin. Exclude coincident trajectories, a meeting at a required cut, and simultaneous meetings sharing a body. Disjoint gates commute. The excluded positions have measure zero at each tested speed.

**At twelve periods, spin 0 returns intact for every regular launch and arbitrary carrier state exactly at speeds $v=m/4$ for integer $m$.** At these speeds the entire four-spin state returns. For necessity, a single occupied carrier that can disturb spin 0 at some regular launch suffices. For a carrier with occupation probability $r$, let $f$ be the fraction of initial positions at which the occupied branch changes spin 0. Its mean Bell fidelity is $1-rf$. With a coherent spin, tracing E for this score removes interference between its two orthogonal occupations. It remains a quantum system for future interactions.

| Speed | Launch fraction $f$ at twelve periods | Occupied branch reverses the shorter sign |
|---|---:|---:|
| 0 | 0 | 83/112 |
| 1/4 | 0 | 367/448 |
| 1/3 | 1 | 83/168 |
| 1/2 | 0 | 137/224 |
| 1/6 | 127/168 | 835/2016 |
| 1 | 0 | 5/14 |

For speed 1/3 the extra particle returns to its starting point after three periods and disrupts the original spin for **every** regular launch at twelve. The initially predicted later cut $2\,\mathrm{lcm}(6,d)$ with speed denominator $d$ also equals twelve in this case. At 24 the disturbance cancels. [Correct recurrence](return.md)

## Finite certificate

Follow each of the three input Pauli generators through the ordinary gates. On a given body its letter stays fixed until that body's next meeting. An inserted Z contributes a minus sign exactly when that letter is X or Y. Preserve three bits, one per generator. The occupied branch is harmless for spin 0 exactly when all three final signs agree with the unperturbed ones.

On a segment $[a,b]$ of body $i$, contacts with E occur when $y+k$ lies between the endpoints of

$$x_i+(v_i-v)t,\qquad k\in\mathbb Z.$$

Count crossings with either orientation. As $y$ advances around the circle each endpoint changes the count by one unless two changes coincide. For signs, add endpoint masks by binary XOR. At a fixed time, collect all masks at the same physical position. Remove zero jumps. There are 112 nonzero time-position pairs. The fourth mask used for the shorter parity score is kept out of this classification.

All positions and times are integer multiples of $1/T$ with $T=336$. Writing an endpoint as $(t/T,A/T)$, its initial-position boundary is $(A-vt)/T$ modulo one. Replacing $v$ by $v+2T$ displaces each endpoint by an even integer. Thus **every parity** repeats in speed after 672 units, even if the orientation changes.

At $t=0,A=0$ the mask is 3, corresponding to X and Y. To avoid a jump there some other endpoint must coincide with it. Consequently $v=(A+kT)/t$ for one of the finitely many nonzero times and an integer $k$ taking the speed into $[0,672)$. This excludes irrational exceptions. The [integer sweep](speed.py) divides the range into 48 adjacent bands. There are 414,268 distinct candidates. Combine all coincident jumps exactly. For survivors check the constant parity and independently visit every open interval. No constant nonzero mask survives. The resulting 2,688 speeds are precisely the quarter steps in the range. Sufficiency follows separately from the four-period identity.

The [volume calculation](motion.py) also tracks the actual number of marked events for each component. With fresh independent carriers an axis receives the factor $(1-2r)^n$ for $n$ such events. Integrate over the lengths of the intervals. Direct rational crossing lists independently verify the counts at sampled midpoints and adverse examples. The total contact integral equals the duration times the sum of relative speeds in absolute value.

## When E is disturbed

[Direct amplitudes](probe.py) use the entire five-spin unitary. A separate isolated reference verifies the returned channel. The shorter experiment uses the original local pointer with IXXX supplied at the period-one cut. The pure plus and completely mixed E preparations give the same unobserved scores for an ideal conserved occupation. The states are distinguishable if E itself becomes accessible.

At speed 1/4, copy E's Z to an initially blank pointer after one period. The Bell score stays 1. Copy X at the same instant, leaving the pointer unread, and it falls to 0.550223. Tracing a pointer coupled to a Pauli $P$ implements $(\rho+P\rho P)/2$. Reversing all the flight gates without access to the pointer cannot generally undo the copy. Reversing the full closed operation including the copy would undo it. Reversal of the flight alone without any pointer was checked by matrix multiplication.

A turn of E around X after every contact breaks the occupation assumption. At 0.05 radians the mean Bell fidelity is 0.942473. At 0.2 it is 0.475052. Adding 0.2 radians to the controlled phase alone gives 0.785574. These are signed changes of supplied gates. There is no observed noise calibration.
