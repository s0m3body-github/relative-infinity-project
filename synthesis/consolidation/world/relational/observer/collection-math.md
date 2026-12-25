# From an ordered threshold to a moving record

[Findings](collection.md) · [Isolated program](collection-program.md) · [Numerical evidence](collection-runs.md) · [Physical assumptions](collection-inventory.json)

## The minimum fixed set

Use the [previously certified launch arc](writer-math.md). Let the allowed gains be sorted by rank $r$ and write $Y_r(n)$ for the terminal bit. Threshold $j$ returns $b_j(r)=[r\ge j]$. For any set of possible queries $A$, define

$$
D(n)=\{j:Y_j(n)\ne Y_{j-1}(n)\},\qquad D_A=\bigcup_{n\in A}D(n).
$$

**Exactly $D_A$ is needed for fixed selection from this interface.** At any omitted change, the two adjacent ranks have the same supplied bits but different required answers for some admissible question. Conversely, telescoping modulo two gives

$$
Y_r(n)=Y_0(n)\oplus\bigoplus_{j\in D(n)} b_j(r).
$$

The zero-rank bit and wiring are part of the chosen experiment. At 3,072 the initial bit is zero. At 91 it is one, so a physical parity reader for that stop would need the opposite initial bit or output convention.

If threshold choices can depend on previous answers, the ideal worst depth is $\lceil\log_2(1+|D_A|)\rceil$. Each leaf of an ordered comparison tree covers an interval of ranks, hence at least one leaf per constant consecutive run of the answer vector. Bisecting the runs attains the bound. That means four adaptive comparisons for stop 3,072 and nine for every stop. We did not supply the physical tree, memory and routing for those counts. The eight-contact test uses a fixed wiring.

For the rational catalogue with $H=3Q$, the [period argument](cost-math.md) gives $K_Q=\Theta(Q^2)$ distinct strings. Every adjacent pair therefore differs somewhere, so $\sum_{n=0}^H |D(n)|\ge K_Q-1$. At stop $n$ the full range of angles has length $0.4n$ degrees and the launch arc has two boundaries per 360 degrees. Each boundary can contribute at most two changes even if sampled exactly. Thus $|D(n)|=O(1+n)$. Both the mean and maximum are $\Theta(Q)$. The complete union has size $\Theta(Q^2)$. This uses the fixed gain interval, a single launch arc, the stated horizon and comparator access.

For the [older parallel instrument](cost-time.md), where the exponential term dominates sampling error and $Q^2 e^{-\lambda_0 T}$ is large, the supplementary communication length is $2\log_2Q-(\lambda_0/\ln2)T+O(1)$. The [evaluated coefficient](observer-queries.json) is 1.83352237 bits per laboratory unit. This is a slope of the scaling term with a bounded remainder. It gives no guaranteed saving per clock tick. The instrument below holds speed fixed and sets the cut by a prepared angle.

## Physical comparisons

Let $G_j$ be the midpoint between adjacent gains and $\delta=(18/999919)/4$. Give every station a sample $s$ within $\delta$ of the true gain. Its relation to every midpoint is fixed. An identical sample at a midpoint, possible if two closed bands touch, would defeat guaranteed identification and leave one comparator critical.

Use the [register interactions](../../../../../simulator/observer_register.py) with profile $W(r)=\cos^2(\pi r/2)$ on $|r|<1$ and zero outside. Its integral is one. The local sample and driver have unit speed and start at $x_i-4,x_i-11$ for station $x_i=-16i$. The stationary probe has a unit real pair at $\arcsin\sqrt{3/8}-\pi G_j/6$ in the common rotating frame. The first contact rotates it by $\pi s/6$ before the driver enters at time 10. The probe's second pair supplies a separate signed tag. All three masses are one. Define

$$
m=\frac83\sin^2\left(\arcsin\sqrt{3/8}+\frac{\pi}{6}(s-G_j)\right).
$$

With relative coordinate probe minus driver, $\dot r^2=1-m W(r)$. The ratio increases strictly with $s$. For $m<1$ the probe comes to rest. For $m>1$ it takes the driver velocity. For elapsed contact duration $d$, their centre of mass and final separation give probe position $x_i-1+d/2$ on passage, $x_i+t-10-d/2$ on reflection at laboratory time $t$ after exit.

By the [barrier integral](cost-time.md) and [Gauss's arithmetic-geometric mean formula](https://dlmf.nist.gov/19.8#i),

$$
d=\begin{cases}
2/\operatorname{AGM}(1,\sqrt{1-m})&m<1,\\
2/\operatorname{AGM}(\sqrt m,\sqrt{m-1})&m>1.
\end{cases}
$$

The slowest passage and reflection at each station occur at the nearest allowed samples. On each side this follows by monotonicity of both arguments of the mean. [Integer bounds](readiness.py) enclose the sine by addition at the reference angle and adjacent Taylor sums, then enclose the AGM between its geometric and arithmetic iterates with integer square roots and directed rounding. Every exit takes less than 16 units from entry. At equality the two particles never complete the encounter.

## When can the sites report the bits?

Here each local comparator can report high only above velocity 0.5 and low only below it, with closed read error $[-0.1,0.1]$. Require strict velocities below 0.4 for low and above 0.6 for high. These thresholds do not operate the moving collector. The [velocity ordering proof](cost-early.md) applies because only the ratio $m$ changes at fixed incident speed. The two nearest samples on opposite sides determine the guarantee at each site.

Write $z=-\dot r$. From the energy equation the incoming time to $z=0.2$ (probe speed 0.4) is

$$
I(m)=\frac{2}{\pi}\int_{0.2}^{1}\frac{dz}{\sqrt{(1-z^2)(m-1+z^2)}}
=\frac{2}{\pi}\int_0^1 \frac{\sqrt{24}\,dt}{\sqrt{(1+24t^2)(m+24(m-1)t^2)}}.
$$

Use $z=(1+24t^2)^{-1/2}$. By symmetry the outgoing time to 0.4 on passage or 0.6 on reflection is $d-I$. Each limiting pass has already entered its unsafe range before the limiting high reaches 0.6. There is no earlier interval in which the site works. Add 10 to the maximum of the two outgoing times over the selected stations.

For the nearest inputs $|m-1|\le0.001$ is checked at every site. Put $A=1+24t^2$ and $B=m+24(m-1)t^2$. The integrand $f=\sqrt{24/(AB)}$ is below 5, $|A'/A|\le\sqrt{24}$, $|B'/B|<0.05$, $A''/A\le48$ and $|B''/B|<0.05$. Differentiating $\log f$ gives $|f''|<300$. The composite midpoint error before multiplying by $2/\pi$ is at most $300/(24\cdot16384^2)$. The [outward packet](observer-readiness.json) bounds the two infima in $(17.20344101,17.20344108)$ and $(17.95138060,17.95138067)$. This is a fixed local comparison. A joint analog decoder could have other deadlines.

## The physical parity register

The collector follows $x=16+t/2$. At time 26 every detached probe is behind the collector. Only high probes catch up. Their contact centres and cumulative fractions for elapsed time $u=t-c_i$ are

$$
c_i=2(26-x_i)+d,\qquad
f(u)=\tfrac12+u/4+\sin(\pi u/2)/(2\pi),\quad -2\le u\le2 .
$$

Extend $f$ by zero and one outside. The pitch and duration bound make the contact intervals disjoint and ordered, even comparing different permitted samples. A tag has signed population difference $C=\pm9/4$. Its permanent link is $(\pi/9)C J W(r)$ with $J=2\operatorname{Im}(a_1^*a_2)$ on the receiving pair. The receiver is real, so $J=0$ persists. The force and reciprocal phase change vanish on this preparation. The derivative with respect to the receiving amplitudes still rotates them. Each full passage adds $(\pi/9)C/(1/2)=\pm\pi/2$. Complex alignment errors can break the reduction.

For the full set take the [binary reflected Gray code](https://tmuetze.de/papers/survey.pdf) $G(r)=r\oplus(r\gg1)$. In the step $j-1\to j$ the changed low binary positions extend through $k=\nu_2(j)$. XOR with the shift cancels all but position $k$. Give station $j$ a link to this pair and alternate signs within each pair. The [enumeration](observer-queries.json) gives loads 176, 88, 44, 22, 11, 6, 3, 1, 1. The memory has one centre of mass.

For a common multiplier $g$ on tag strengths the active prefix makes each pair's final angle zero or $g\pi/2$. Hence $1/2<g<3/2$ preserves its binary population threshold. This does not certify the later analog program. For independent angular errors the sufficient sum of absolute errors is strictly below 45 degrees per pair, including any spurious turns. For eight equal allowances each must be below 5.625 degrees. For 176 use $45/176$ degrees. A missing contact or independent additive errors can defeat alternation.

## The last required contact

Let $X$ be the leftmost assigned position and $j$ its threshold. Write $c_*$ for its latest possible centre, attained at rank $j$ with sample $w_j-\delta$. Suppress future tag interactions at a common time, keeping all current mode values. At $c_*$ this last rank is exactly at a half population. Just after $c_*$ every required final turn is beyond halfway. The other ranks have either finished earlier or have no last turn. Thus $c_*$ is the infimum for eventual correct binary export.

To exclude every earlier cut, in a quiet gap use the next threshold's adjacent ranks. For a live turn before the last on the single-pair track, take the rank just activating that turn. It needs to cross halfway. The rank just activating the next turn has a higher sample and thus an earlier centre at the current station. Once the first rank succeeds the second has the same parity and still lacks its next turn. They require opposite outputs. On the full track consecutive Gray changes use different pairs, so the next needed pair cannot yet have the correct value at its first differing rank. During the final turn the adverse last rank fails until the centre. This reasoning uses only the declared population outputs. A more sensitive observer might exploit partial phases or arrival times.

For each output pair an equal-mass blank at speed $-1/2$ exchanges with the observer around $B=2(26-X)+32$ at relative speed one. The full swap ends at $B+1$. The carrier meets its target at $B+18$. The relative kinetic energy is $1/3$, the barrier is $2P_2/3$, and a high bit gives target velocity $-1/2$. At nominal complete rotations the encounter takes at most four units. At the exact half threshold there is no exit. Arbitrarily close to it the separation time is unbounded. For a finite check by $B+64$, a cut $10^{-8}$ after $c_*$ is already sufficient. The last half-turn population margin then exceeds $10^{-10}$ by the displayed $f$, and earlier turns are further along. The [slowest bound](observer-readiness.json) at unit speed for $|m-1|\ge10^{-10}$ is below 16.424. Double this for the half-speed collision. No claim that $c_*$ itself suffices by a fixed deadline follows.

## Distance and relativity

If indispensable record $i$ cannot start travelling before $\tau_i$ at $x_i$, point signals propagate at speed at most $u$, and the receiver is fixed at $x_O$, then

$$
T\ge\max_i\{\tau_i+\|x_i-x_O\|/u\}.
$$

Apply this to the actual emission points and necessary records, with no alternative earlier access. Absence of a message also needs a meaningful deadline. A fixed-spacing track at one endpoint costs $\Omega(Q^2)$ for the full union. In dimension $d$ a ball of radius $R$ can contain at most $O((1+R)^d)$ sites at bounded density, hence $\Omega(Q^{2/d})$ flight time for a fixed receiver and $\Theta(Q^2)$ indispensable sources. At spacing 16 the [positive-orthant examples](observer-delivery.json) have radii 5,632, 329.46 and 129.00 for 352 sites, excluding the origin. These are geometric comparisons. Routing, crossing constraints and synchronized sources could cost more.

The compact apparatus has a moving receiver and instantaneous forces inside a finite range. Its measured arrival times use the explicit trajectories above. The separate [relativistic test](delivery.py) supplies laboratory emission events $(10+d,x_i+d/2)$ for high signals. Set light speed 2, tag speed 1 and receiver speed 1/2. Update the oriented pair at coincidence, where the real input makes the reciprocal generator on the tag zero. Tag rest mass includes its action divided by $c^2$. The single-bit target uses equal masses with $2Mc^2(\cosh(\operatorname{artanh}(0.5/c)/2)-1)=1/3$. Its point collision swaps velocities for a high signal. Boost and intersect the worldlines anew. Compare local encounter order, the receiver's proper time, rest-frame kinetic threshold, four-momentum and the recovered laboratory response. The five-frame test conditions on the source events and point rules. It establishes no covariance of the full station force or downstream program.
