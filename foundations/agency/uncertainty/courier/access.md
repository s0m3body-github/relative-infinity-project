# Can a choice be invisible at every visit and readable across visits?

[Overview](README.md) · [Initial question](protocol.md) · [Simultaneous probes](joint-plan.md) · [Working assumptions](inventory.json)

## The physical boundary

Use the [four existing trajectories](../../../../quantum/energy_exchange/assembly/memory/transfer/dependence.md). On a unit ring the initial positions are $(0,5,22,25)/28$ and the speeds are $(1,2,3,5)$. Each crossing applies the same two-spin gate $(R_x(\pi/2)\otimes R_x(\pi/2))\,CZ$. A lap means one unit of elapsed coordinate time. The order of 13 contacts repeats. With the first position held fixed the previous open tolerance of $1/56$ on each other position still applies to this orbit. It does not apply after inserting a fifth trajectory.

Start spin 0 in a known axis eigenstate of unknown sign $(-1)^h$. Spins 1, 2 and 3 are independently maximally mixed. The target product $P$ is XIII for X. The other axes are separate experiments. Thus $\rho_h=(I+(-1)^h P)/16$. After one lap X becomes IXXX, the initial parity of the earlier experiment. The unobserved signed spin returns on body 1 at 11 and on 0 at 12.

A visitor can use one specified body after any chosen subset of laps 1 through 10. Only the visitor's memory can persist outside the ring. It may have arbitrary auxiliary systems initially independent of the preparation. It gets neither future signals nor the preparation label. We charge access to the spin, the timing, the initial memory and the operations separately. A measuring device with an initial purification of the mixed spectators has a different contract.

## An exact test for any such local visitor

Pull each allowed X, Y, Z on the chosen body back to time zero by the *unperturbed* circuit, $B_t=U^{-t}B U^t$, where $U$ is one lap. Modulo scalar phase, Pauli products are binary vectors with two bits per spin and multiplication is addition. The commutation pairing counts sites with two unequal, nonidentity letters modulo two. It is nondegenerate since a local test detects any nonzero letter. Let $V$ be the span of all the allowed products.

**Outside $V$ the two signs give identical complete visitor states.** If $P\notin V$, extend a basis of $V$ by $P$ and take a linear functional vanishing on $V$ and taking value 1 on $P$. The pairing represents this functional by a Pauli $Q$. Conjugation by $Q$ swaps the input signs. At every visit its unperturbed forward image commutes with the full single-spin algebra, so it acts as identity on that spin up to phase. It commutes past *every* visitor operation, including one controlled by earlier records. Between visits it propagates by the physical circuit. At the end it acts only on discarded spins. Tracing them out proves the claim. This argument also allows the visitor to skip contacts adaptively within the offered set.

**Inside $V$ a single coherent probe suffices.** Write $P$ as a product of the allowed factors. Combine all letters at the same time and site, keeping one phase for the whole word. Prepare a co-moving probe in $|+\rangle$. Let its 1 branch apply each chosen Pauli locally. The two final branch operators differ on the right by $i^kP$. Cancel $i^k$ on the probe and read X. For the two specified input signs the probe factors from exactly the unobserved final spin state. The apparatus can disturb intermediate histories. If the input was instead half of a Bell pair, losing this probe dephases the recovered spin in the chosen basis and leaves Bell overlap $1/2$.

**A second implementation needs only ordinary signed measurements and prescribed rotations.** Work backwards from the last reading. Let $C$ be the later parity observable expressed at launch. Multiplying the outcome of an earlier projective Pauli reading $B$ into that parity replaces $C$ by $(BC+CB)/2$. For commuting products this is $BC$. For anticommuting products it vanishes. In the latter case apply $\exp(-i\pi B/4)$ locally instead of reading. Its adjoint action takes $C$ to $iBC$. Induction gives the desired sign after a fixed polarity correction. The later spin return can change.

With just projective Pauli readings and no rotations the backwards search may retain only commuting extensions. Indeed, each individual signed branch sends $C$ to $(I\pm B)C(I\pm B)/4$. This is zero or a linear combination of $C$ and $BC$ for Pauli $C$. Thus every adaptive branch effect lies in the span searched. Orthogonality to $P$ implies that no branch probability can distinguish the signs. This narrower lower bound excludes other instruments.

## What the visitor actually did

[All 4,096 body and visit combinations](access.json) for each axis were checked two ways, by products and by independent forward propagation of a sign-reversing perturbation. [Spin amplitudes](meter.json) tested the earliest paths and their controls. Subscripts below denote laps.

| Body | Earliest coherent X path | Invisible sign flip through lap 3 | First possible with just projective readings | Return probability using the early readings and rotations |
|---|---|---|---:|---:|
| 0 | Z₁ Y₃ X₄ | YIYI | 4 | 1/2 |
| 1 | Y₂ Z₃ Z₄ | ZXIX | 6 | 1/2 |
| 2 | X₁ X₂ Y₃ Y₄ | ZYXY | 6 | 1/2 |
| 3 | X₁ X₃ Y₄ | YXXY | 7 | 1 |

Every snapshot on 2 and 3 is silent for all three axes. On body 3, read X at 1, rotate about X by a quarter turn at 3 and read Y at 4. The **negative product** is the initial X sign. This works even though the untouched spin at each of those visits has the same density matrix for either input. Replacing the rotation with another reading loses the distinction. Dropping any one of the three contacts also loses it. The coherent variant has the same sensitivity to losing the probe's relative phase.

## Four individually successful observers can obstruct each other

For a common target, install the four calibrated coherent paths at once. Let $z_i$ be the computational basis index of each probe. Collect the controlled Pauli factors in initial coordinates by visitor. Each interchange of anticommuting factors changes the phase by $-1$. Denote by $K_{ij}$ the parity of such interchanges between visitors $i$ and $j$. Reversing their order gives the same parity since their total products commute. Simultaneous contacts on distinct spins commute as well. After the solo calibrations the exact probe amplitude for $m$ visitors is

$$2^{-m/2}(-1)^{h\sum_i z_i+\sum_{i<j} K_{ij}z_iz_j}.$$

A nonzero row of $K$ makes its probe locally maximally mixed, since the off-diagonal entry sums a nonconstant parity over the other probes. The full states at the two signs are orthogonal. Their relative sign is a nonconstant parity.

For the four earliest X paths the edges are 01, 02, 12 and 23. Every all-X outcome has probability $1/16$ for either sign. Flipping bit 3 changes the amplitude by $(-1)^{h+z_2}$, so $X_3 Z_2$ reads the sign. [All subsets and all 81 local basis choices](agreement.json) give precisely two inclusion-minimal sufficient sets, 23 and 012. Trace distances of the reduced states agree with the best product readings on every subset. A collective mathematical decoder would be a different instrument.

The [delivery experiment](agreement.py) copies the Z reading of probe 2 into a fresh blank at lap 4. A selective carrier travels at speed 4. Probe 3 catches up around the ring after $25/28$ of a lap. The arriving bit controls Z on probe 3, whose own X reading now suffices. Success is 1 at $137/28$, 1/2 for no delivery, an X copy or a mixed replacement, and 0 for an inverted message. We supply the carrier, routing, two controlled gates and independent memory. Unrelated crossings are inert on this auxiliary channel.

Alternatively, [search over all compatible schedules](joint.json) with each probe required to work also on its own. There are two four-probe combinations by lap 4 and 256 by lap 5 for X. The earliest compatible set needs lap 5 and 16 controlled visits in total. The Y and Z controls both allow lap 4, with eight and ten contacts respectively. This minimum is for the stated probe family and single-site local reads. No lower bound on arbitrary cooperative instruments follows.
