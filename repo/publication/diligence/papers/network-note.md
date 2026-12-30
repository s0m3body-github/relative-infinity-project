# Two timing assignments and a link diagnostic for a four-station test

**A rectangle needs just two assignments of the stations for the all-frame ordering problem below. A link fidelity of 92% can put the same experiment on either side of the correlation threshold.** The measurements needed to assess a network are the rate of complete preparations and the errors on each axis at the age when those links are used.

The target is the [Li, Hu, Deng and Scarani inequality, Eq. 5](https://arxiv.org/pdf/2608.05271#page=3). With outcomes $\pm1$, use

$$
T=\langle A_0(B_0+B_1)+A_1D_0(B_0-B_1)\rangle
+2\langle C_0 D_0+A_0 C_1 D_1\rangle .
$$

Sample ABD or ACD, skipping the other late measurement. If the two triples extend to a common nonsignalling distribution with B and C local conditional on the earlier A and D outcomes, $T\le6$. See the [derivation and earlier work](cluster.md). A violation challenges that completion under the timing and marginal assumptions. It would not be a signal sent by quantum mechanics.

## Why exchange ends?

Start from [Bancal et al., Appendix E](https://arxiv.org/pdf/1110.3795#page=11). In units of $h$ and $h/c$, schedule A and D at $(6,1),(6,0)$ at time zero. Put B and C at $(0,1),(0,0)$ with independent schedules in $[1.4,2.8]$. Allow $\pm0.18$ timing error per event. Repeat with all roles reflected through $x=3$.

* For a preferred frame with velocity components $(u,v)$ in units of $c$, order by $t-ux-vy$. If $u\ge0$, the first assignment separates any late from any early event by at least $1.4-0.36+6u-|v|\ge0.04$. Exchanging the extreme late times allows either BC order. Reflection covers $u\le0$.
* A possible ABC receiver at $(0,4)$ at time 7 has every required light arrival by $\max(0.18+\sqrt{45},2.98+4)<7$. D cannot reach it before $\sqrt{52}-0.18>7$. Reflect in $y=1/2$ for BCD. These hypothetical receivers constrain signalling. The sampled triples remain ABD and ACD.
* One fixed assignment with fixed events would need B after A in every inertial frame. B would then lie in A's causal future. Every BCD receiver could receive A, contradicting the exclusion. This lower bound concerns this ordering requirement.

The [timing certificate](rectangle.md) leaves only $0.02h/c$ spare for the tightest required arrival. Account for lab motion, rotation and propagation delays. The time range brackets both orders. It does not by itself establish isolation on sampled runs. Establish transport of the skipped marginals to common hypothetical isolated events, free settings and absence of advance information about the skip.

## Why measure both axes?

Prepare $(|0000\rangle+|0011\rangle+|1100\rangle-|1111\rangle)/2$ in ABCD order. Measure $(Z,X)$ at A, C and D and $(Z\pm X)/\sqrt2$ at B. Keep C at the hub and teleport the other three qubits over independent Bell-diagonal links before choosing settings. For each link with Pauli error probabilities $(F,p_X,p_Y,p_Z)$ in identity, X, Y, Z order, put $x_i=2(F+p_X)-1$ and $z_i=2(F+p_Z)-1$. Use unit factors at C. Conjugating each term gives

$$
T=\sqrt2(z_A z_B+x_A x_B z_D)+2(z_C z_D+z_A x_C x_D).
$$

| Perfect detection and signs, $F=0.92$ on every link | $T$ |
|---|---:|
| Equal X, Y, Z fault probabilities | 5.51958 |
| All faults on Z | **6.09208** |

Independently, even with a perfect cluster, symmetric 97.1% sign fidelity at every site gives 5.88358. For independent equal efficiency $e$, the [miss-flag test](readout.md) requires $eT>6+8(1-e)$. The positive ideal example does not automatically pass after losses.

**What to report.** Record heralds before choices, link ages, Pauli error estimates by age, X and Z correlations, raw sign errors, misses, time tags and duty cycle in both assignments. Retain every trial after heralding. Correlated faults require joint data. Averages over separate best runs cannot certify the target.

At **92% global white-noise visibility**, a different parameter from link fidelity, and **99% independent efficiency**, the [two-series design](rate.md) requires 60,000 trials on the tested grid. Each assignment must reject. A year requires 6.85 usable four-node trials/hour. In the ideal parallel star with unlimited storage and unit yield, three independent exponential links of rate $\lambda$ give $6\lambda/11$. Using [Delft's two-node benchmark](https://arxiv.org/pdf/1508.05949#page=4) on each link gives 0.60744/hour, about **11.3 years** for both assignments on one network. This is a conditional engineering target. A network demonstrating the joint timing, error and rate requirements remains to be identified.
