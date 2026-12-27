# Can we locate an individual by following a change in susceptibility?

[Study](README.md) · [Prediction](protocol.md) · [Contact law](../boundaries/contacts.md) · [Tests](cycles.json)

One possible boundary is the smallest group that can explain each site's actions from the group's own initial state. Another is the set of sites connected by changes in **how strongly a future input can affect a decision**. These criteria disagree even when each unperturbed action is identical. A physical cycle gives evidence of reciprocal control in an experiment. Its connected components do not uniquely identify subjects.

## Use the same contacts

Use the [previous four sites](../boundaries/contacts.py) in a line. Each outer pair exchanges one bit every tick. Each direction of the central contact is independently scheduled. After cancelling the known local question, write the action at site $i$ and the next incoming memory as

$$
a_i(t)=m_i(t)\oplus g_i(t)z_i(t),\qquad
m(t+1)=A_t a(t)
$$

over the binary field. Here $A_t$ adds the admitted neighbour bits by XOR. Each new site record uses its actual incoming bit. The initial gate $g_i(0)$ is open. Later gates use either the preceding local comparison $a_i(t)\oplus m_i(t+1)$, just the incoming bit $m_i(t+1)$, or a permanent one. The new input $z$ is a forced experimental alternative. With $z=0$ all three rules reproduce the earlier action records. The gates are additional state. Equal ordinary actions need not mean equal complete devices.

For each horizon $h=1,\ldots,6$, use the first $h$ slots of a schedule and repeat them once. At the endpoint $h$ fit the finest partition for which each output depends only on the initial bits of its block. Separately require the same for the full transcript through $h$. The first fit uses the zero and four single-site words. The check compares all 16 initial words on all 15 partitions. There is a unique finest partition here. Every coarsening also passes.

## Measure a return with three switches

Choose distinct sites $i,j$. At times $0,h,2h$ set the alternatives at $i,j,i$ to $u,v,w$ respectively. Hold all others at zero. Read the last local action at $i$ in the eight treatments. The XOR

$$
C_{ij}=\bigoplus_{u,v,w\in\{0,1\}} a_i(2h;u,v,w)
$$

asks whether the first switch changes the effect of the second on the sensitivity to the third. It requires controlled repetitions and a readout of the final response. No device reads preparation labels or the verifier's log. Join sites with $C_{ij}=1$ and report connected components. Chaining such edges need not imply direct influence between every pair in a component.

There is an independent short calculation. Put $P=A_{h-1}\cdots A_0$ and $Q=A_{h-2}\cdots A_0$ with $Q=I$ at $h=1$. The changes in the gate vector after one window from changing its first action are

$$
R=P\oplus Q\quad\text{(comparison)},\qquad
R=P\quad\text{(incoming)},\qquad R=0\quad\text{(fixed)} .
$$

Indeed $P$ propagates to the new incoming bit and $Q$ to the action just before it. The coefficient of $uv$ in the second switch's action at $j$ is $R_{ji}$. Propagating through the identical second window gives coefficient $R_{ij}R_{ji}$ for $uvw$ in the final action. The XOR over the eight settings extracts just that coefficient, independent of the starting word. A single physical route across the middle in one direction cannot produce a cross-pair return. This statistic is specific to this law, intervention and time ordering. A zero need not exclude all feedback in a more general system.

## Results

The [reduction](cycles.json) checks 4096 pairs of six-slot masks at each of six horizons, all 12 ordered pairs of sites, three gate rules and all starting words. The shorter prefixes repeat across schedules. These are design counts, not independent samples. Packed trials were also checked by scalar evolution for every rightward schedule with the leftward direction fully cut and fully on.

| First window $h$ | Endpoint and comparison agree | Transcript and comparison agree | Comparison and incoming agree |
|---:|---:|---:|---:|
| 1 | 2048 | 2048 | 4096 |
| 2 | 0 | 2304 | 0 |
| 3 | 1152 | 1024 | 2688 |
| 4 | 128 | 1856 | 256 |
| 5 | 1800 | 1760 | 1848 |
| 6 | 120 | 1964 | 240 |

Each denominator is 4096. At $h=2$ the endpoint propagates over an even number of links, so it only couples sites on the same side of the odd/even site partition. The comparison also uses the previous action. Each permanent pair contributes a reciprocal one-step term that cannot be cancelled by any two-step path. The partitions cannot agree.

* **One-way middle, first step.** A functional partition puts all four together because an outside input can cross. Both variable gates return only within the outer pairs. With no middle link there is also no cross-pair return. With fixed gates the three-switch effect is always zero, even on a connected line.
* **Always open in both directions, six steps.** The old transfer is $P=I$. Four independent singleton blocks explain the endpoint. The transcript needs all four together. The incoming gate has no intersite return at this horizon. The comparison gate links all four through the preceding actions. Here even moving the endpoint test to $2h$ leaves $P^2=I$, while the transcript still needs one block. The discrepancy survives matching the final time.

In the data, equal digits mean membership in the same block in site order. For example, 1122 denotes two neighbours per block and 1221 the mirrored pairs. Each rightward row stores six horizons for left mask zero, then six for mask one and so on. The last two integers encode the 12 ordered effects in lexicographic order, least significant bit first. For the always-open case see the six entries under **63-63** in the audit examples.

These examples separate propagation, retention and the ability to change another site's future sensitivity. They use unit delays, two identical windows and explicit interventions. No conclusion about a unique boundary at arbitrary delay or about the subjective unity of a biological system follows.
