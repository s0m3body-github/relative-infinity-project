# Four encounters suffice in a reversible world

[Study](README.md) · [Prediction](order-plan.md) · [All 6,000 flights](order.json) · [Coarse timing prediction](timing-plan.md) · [Timing counts](timing.json)

A regularity in a preparation can become a local memory, control later changes and travel to a detector even if every complete state has a unique successor and predecessor. Here is an explicit example. Its point is to separate the need for fresh choices from the need for a physical correlation. This is a different implementation of the tracking task from the [quantum wave](exchange.md).

## One continuous run

Take a ring of 1,024 sites. A carrier at $4d$ has one spin $m$. Track A translates one cell to the right in the first half of each tick. Track B translates one to the left in the second. An occupied lane cell at the carrier swaps its bit with $m$ before leaving, and an arriving visitor swaps again. Holes pass freely. No gate depends on the other lane. A translation, a swap and a controlled XOR into the detector are all reversible. Read the detector after the last reporter, before any return to the carrier. Nothing is thrown away, reset or sampled during a run.

The source prepares a fixed colour schedule $b_i$ on **both** tracks. In slot $i$, starting at zero, put the visitors at $-L_i+8a_i$ and $L_i+8c_i$ with $L_i=24+32i$. All variables except positions and times are bits. Set

$$c_i=a_i\oplus d\oplus b_i\oplus H.$$

The target $H$, $d$, $m$ and the two masks $r_0,r_1$ are independent and fair. For the four-slot version use 0101, with $a$ equal to $r_b$ on the first occurrence of colour $b$ and its complement on the second. These probabilities describe counting over initial conditions. Every choice works individually.

Compare the *entire initial registers* given each target, including carrier location and all launch times. A and M are independent of $H$. For A and B the only dependence is through $d\oplus H$, still fair. For B and M, changing $H$ is equivalent to complementing both masks, a permutation of the sample. The fixed reporters add no information. Thus any two registers give zero information about $H$, while three suffice. This statement concerns the named registers. An additional copy of $d$ alongside both tracks would reveal the answer. The source encodes a three-way relation in the first place.

## Why the contact order writes

Arrival ticks are $t_A=L_i-8a_i+4d$ and $t_B=L_i+8c_i-4d$. Their difference is a multiple of eight. Each visitor departs one tick after arriving. If the ticks differ, the two equal swaps by each visitor cancel. If they agree, A arrives, B arrives, A leaves, B leaves. Following the registers in order $(M,A,B)$ gives

$$(m,b,b)\to(b,m,b)\to(b,m,b)\to(m,b,b)\to(b,b,m).$$

The overwritten bit leaves on B. Interleaving requires $a+c=d$ as ordinary integers. This forces $b=H$. If $d=1$, every occurrence of $H$ writes. If $d=0$, a write requires $a=c=0$, and one of the two occurrences has exactly that value. Every balanced order works. Once aligned, every subsequent completed pair leaves the bit aligned. Intermediate spins can still change. A repeated block gave zero net changes between successive slots, and a switch of target caused exactly one. The initial block averaged half a change. The detector bit alone never identifies which exchange was decisive.

To read, append two zero-coloured pairs at $(a,c)=(0,0),(1,0)$. Exactly one interleaves, clearing M and sending its old bit along B. A fixed detector at −8 XORs in the bit of each marked B arrival. Its resulting bit is the only observer output. The marks identify reporters, never the active pair. The simulator retains snapshots solely to audit where information was lost. [Forward and inverse gates](order.py)

| Intervention | Stored after training | Correct at detector |
|---|---:|---:|
| Unchanged | 1 | 1 |
| Replace the location key in the source by an independent bit | 1/2 | 1/2 |
| Omit B during training | 1/2 | 1/2 |
| Keep only arrival exchanges throughout | 1/2 | 1/2 |
| Swap trained memory with a blank before reporting | 1 | 1/2 |
| Flip trained memory before reporting | 1 | 0 |
| Disable detector | 1 | 1/2 |
| B before A throughout | 1 | 1/2 |

The last row matters. The outgoing old bit now rides A. A missing observation need not mean the underlying memory was lost. The independent location key also preserves every two-register initial law of the successful ensemble.

## Why four is sharp here

Keep the binary encoding, fixed colour strings, fair independent starting spin, location and target, and location-independent complementary masks. The qualified task is to store $H$ in M and read that spin by the specified reporters. A colour absent from the schedule gives conditional success $1/2$ when it is the target. For a single occurrence the only error requires $d=0$, $a=1$ and the wrong initial spin, giving conditional success $7/8$. Two or more occurrences can always provide complementary values, giving 1. Average the two colours and optimize the allocation.

| Training pairs | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Best success | 1/2 | 11/16 | 7/8 | 15/16 | 1 |

The [exhaustion](order.json) covers all 31 colour strings and every pair of complementary A schedules. Mixtures cannot improve a linear objective. In fact at fixed $d$ the two privacy conditions involving M require the distribution of A to be invariant under global complement, since switching $H$ complements B. With masks independent of the starting spin, allowing different such distributions for different $d$ leaves the bound unchanged. No general lower bound on other encodings or other devices follows.

## Coarse timing and its price

A common B delay of +1 during the original training drops the reading to chance. At −1 it stays perfect. At −8 it is always wrong. Give each pair four copies at displacements $s=-3,-1,1,3$ on B plus an unknown common integer offset $\delta$ in $[-3,3]$. Allow a new offset on **each** group of four, including the two reporter groups. Use a 2,048-site ring. Mark reporters on both tracks and accumulate their XOR at the antipode, after passage and before recirculation. The detector stores one bit and has no access to the order or the delays.

The arrival difference becomes $8(a+c-d)+s+\delta$. The contact orders interleave for differences in $\{-1,0\}$ with A first and $\{0,1\}$ with B first. Since $|s+\delta|\le6$, an unequal integer sum cannot enter either set. For an equal sum exactly one copy works under either order. The extra copies undo themselves. The procedure therefore reads exactly at the cost of 16 training pairs and eight reporting pairs. The device is still clocked.

Even allowing the **same** unknown offset throughout, consider just A first and offsets −3, −1, 1, 3. Their four allowed displacement sets are disjoint. With $d=0$ each of the four sets needs two chances per colour to guarantee $a=0$ for both masks. Hence at least 16 training pairs are required under these bounded displacements and the same encoding and independence assumptions. This matches the construction.

| Errors in the 24-pair experiment | Stored | Read |
|---|---:|---:|
| Common within each group, all six groups independent | 1 | 1 |
| Same seven offsets independently on each pair | 0.897514 | 0.773342 |
| Within-group offsets chosen to prevent interleaving | 1/2 | 1/2 |
| Independent location key | 1/2 | 1/2 |
| Only one detector direction, common within group | 1 | 5/7 or 11/14 |

For the third row set $\delta=3\,\mathrm{sign}(s)$, with no knowledge of the data. This prevents all writes. Outside the promised range a fixed +4 already reduces both scores to 1/4 with A first. Losing any one of the four displacements also breaks the guarantee.

[Integer propagation](timing.py) retains multiplicities at every spin and detector value, with no conditioning. Future reporters affect the detector only by XOR, so their accumulated parity can be counted before they reach it. At each order there are $32\cdot7^6=3{,}764{,}768$ coarse histories. Independent errors give 4,741,052,955,124,484,242,832 correct readings out of 6,130,599,404,178,125,260,832. A separate tick simulation checked 4,352 flights against the ordered contacts, including one-copy and outside-range cases. It restored the complete initial states by reversing every gate.

The result gives an operational distinction between clocks with the same marginal timing noise. Correlation between timing errors can be a usable resource. The design supplies tracks, colours, a privileged carrier, structured timing and an apparatus. No part discovers its own boundary.
