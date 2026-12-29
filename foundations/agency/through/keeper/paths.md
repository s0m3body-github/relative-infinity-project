# Can an internal observer tell which uncertainty reached its next action?

[Overview](README.md) · [Registered audit](audit.md) · [Clocked comparisons](keepwire.json) · [Exact audit](keepaudit.json)

## The physical boundary

Use the [previous two-visit actor](../twins/records.md). At each launch settings $x,y$ go to the two sources. Measure a new pair with fair local signs $A,B$ and write $C=(-1)^{xy}B$ for the adjusted remote sign. For the primary run use the earlier Bell axes and one extra independent reversal with probability $(1-\sqrt2\,v)/2$ on the measured local bit, giving $E[AC\mid x,y]=v=0.7$. This is an imposed visibility. Two independent fair tag signs multiply the two traveling results. The local mask $M$ multiplies the local input. Each actor uses its resulting sign to select which cell to toggle first, then toggles the other. The AND of the cells finishes at one on every branch.

A comparator receives the visits, settings and both protected tag records only after commitment. On probes it removes the tags and sends the single product $Z=MAC$ to the controller. **Only one bit of the controller survives from a completed probe to the next.** Program digit $i$ maps the old bit and report to the next bit. The clock supplies that digit independently of the records. The terminal memory sign $G$ multiplies the local return before its first visit. The next remote record reaches the scoring apparatus after that action is fixed. Neither actor reads the hidden sign, source labels, logs or score.

The [simulation](wire.py) propagates joint masses, sums over physical outcomes and implements the delay as an arrival condition. Use two links each way and a separation $d>4$ links. Inputs start at tick zero, the inbox is sampled at four, the first visit commits at five, and the remote record can arrive at $5+d$. Earlier probes have enough time to clear their work. At the final cut a late packet is discarded. Compare slack $d-1,d,d+1$ and a closed receiver. Dispatch a different program in advance if one fewer hint is guaranteed. If $g$ additional mask transitions occur, waiting for a lost last probe costs one extra factor of $c$ beyond $c^g$. A closed receiver has zero correlation with a fair mask. The transition rate per tick, independent clocks and energy supply remain to be implemented.

For the live path let $L$ be the first visit sign after removing the terminal tag for scoring. The fresh source pair is independent of the past. Thus
$$
L=G M A,\qquad E[LA]=E[GM],\qquad S_{\rm tag}=4E[LC]=4v E[GM].
$$
The correlations and score refer to populations with the prescribed uniform settings. The completed task score stays fixed. At $n=16$, $c=1$ the one-bit controller recovers $E[LA]=0.8022922$ from zero before the first delayed comparison. The decoded Bell score is 2.246418. These predictions are theoretical.

### What can imitate it?

| Terminal mechanism at this setting | Correlation with the tagged wire's original bit after decoding | Decoded score |
|---|---:|---:|
| Live route | 0.802292 | 2.246418 |
| Stored program with the other setting supplied | 0.802292 | 2.246418 |
| Same fair mask on both sides, fixed correction | 0 | 2.800000 |
| Substitute pair, neither tag or just one leaked | 0 | 0 |
| Substitute after correction given both tags | 0 | 2.800000 |
| Substitute before correction given both tags | 0 | 2.246418 |

A common mask cancels from the calibration product leaving the memory without evidence. The two-leak substitutes are deliberately allowed to use the tags independently of the tagged signal. The preloaded alternative stores the local orientation and mismatch. It needs access to the first setting when producing the second output. It violates the isolated-source premise. A stored tape conditional on these different physical connections and a fresh law can have exactly the same allowed records. Fixing the simulator's event order must not itself provide the extra channel.

## A compensation that needs no leaked tags

The next comparison keeps the tag copies isolated. The environment has an additional return path **between rounds**. It can propagate copies of the previous classical spin results and settings to a meeting point, then send a common instruction to the later source and gate before the next settings are drawn. A longer preparation interval accommodates the required travel. The environment and its private carriers are outside the observer. There is no copying of an unknown quantum state.

For one calibration round use a fair mask $H$ and $E=AC$ with mean $v$. The controller stores $Z=HE$. The environment sets a sign $F$ of mean $k$ using a specified conditional distribution given $E$, independently of $H$ and the new pair. It reverses the second local sign $U$ at the source when $F=-1$ and applies the same change to the gate. The **actual emitted sign** is $A'=FU$, the gate uses $HF$, and the terminal remote sign is $C'$ with $E[UC']=0.7$. With tags removed at the collector,
$$
L=Z(HF)(FU)=EU,\qquad LA'=EF.
$$

The first equality hides the dependence of $F$ on the earlier parity from the controller. The second determines exactly how well it recovered the emitted sign.

Hold the base spins, settings, $H$ and any public interventions fixed and vary only the conditional generation of $F$. Both copies of $F$ cancel for every terminal tag. The first visits and correction bit were fixed before this compensation. Thus every allowed record agrees path by path, including an audit of **only the first** emitted sign. A policy choosing its next tag or permitted setting from previous public observations inherits the same indistinguishability by induction. The claim excludes access between the two changes, control of one copy independently, or a side channel reporting timing, failure or energy use. A deliberately broken copy is itself a distinguishing intervention.

The mask histories $(H,HF)$ and each individual source calibration agree in law across these mechanisms. A joint audit of internal histories can distinguish them. Precommitting $F$ independently of the first parity forces the middle case. A hidden common ancestor correlating $F$ and $E$ would defeat that independence even if the decision were earlier.

### Sharp ambiguity interval

The two marginals fix the masses of $E=+1$ and $F=+1$. Overlap these sets as little or as much as allowed. The agreement interval is
$$
\frac{|v+k|}{2}\le P(L=A')\le1-\frac{|v-k|}{2}.
$$
Every point is realized by a conditional instruction. Independence gives $(1+vk)/2$. The isolated terminal source and decoded visits have scores $2.8k$ and $2.8v$, respectively. These equalities assume the specified source convention and tag correction.

| Calibration contrast v and mean instruction k | Lower agreement | Independent | Upper agreement | Terminal score in all three |
|---|---:|---:|---:|---:|
| 0.4 | 40% | 58% | 100% | 1.12 |
| 0.7 | 70% | 74.5% | 100% | 1.96 |
| 0.9 | 90% | 90.5% | 100% | 2.52 |

For $v=0.9$ the **calibration** uses an aligned spin setting with visibility 0.9. Only the subsequent task uses the random Bell settings. Assigning 0.9 to every signed Bell correlator would exceed the quantum bound. The last row shows that even a terminal Bell violation can coexist with a ten-point uncertainty in the recovery of the original sign. It gives no violation of the [earlier transmission theorem](../twins/records.md). Each physical gate remains sensitive to its traveling bit. Correlation with the original signal asks a different question.

### Which extra record matters?

Copy the last emitted classical outcome on an isolated line, keep it inaccessible until the visit is committed, and compare it with $L$. This supplies one additional bit per audited episode. For two couplings the total variation distance of the enlarged record laws equals their absolute agreement difference. The match event attains it and the full $(E,F)$ tables already have just that distance since their marginals agree. No further processing can increase the distance.

[Exact enumeration](audit.py) covered 414,720 weighted branch entries, including zero weights, across 81 parameter pairs and five couplings. It factors out the known remote setting relabelling. The record laws were compared including both pairs of tags. For independent episodes with perfect isolated copies a predeclared upper-tail test of 40% versus 58% uses at least 34 matches in 67 audits. Its size is 0.0484563 and power 0.907098. This is the first sufficient sample for this nonrandomized threshold test at 5% size and 90% power. For 90% versus perfect recovery, 29 matches out of 29 suffice. A sensor that changes the emitted bit or feeds the actor is a different experiment.

The memory bit, internal error process, independent tag supply, private feedback copies, source pairs, comparator, timer and audit channel have different costs. Only the across-gap controller memory was restricted to two states. Nothing in these calculations places a subject at the boundary or establishes fundamental randomness.
