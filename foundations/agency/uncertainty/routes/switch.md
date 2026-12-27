# Can an instrument plant its own evidence?

[Overview](README.md) · [Carrier protocol](carrier-plan.md) · [Resource protocol](capacity-plan.md) · [Contact code](carrier.py) · [Observed returns](carrier.json)

## A prediction made two ticks early

Use $m$ parallel copies of the [nine-site transport](../traffic.py), one chosen contact per round and a fixed selector at the distant output. In each line the third left-moving bit at site eight is due at site four on tick four. Fresh packets replace spent ones. The geometry is supplied, as is addressability of a local bank. The controller has no access to the unknown selector or sign.

| Tick | Local process |
|---:|---|
| 0 | At site eight, copy one classical payload bit $z$ into a blank without altering it. Send only the address one edge. The writing control instead replaces the slot with the visible bit and expels the old one. |
| 1 | At site seven XOR a local switch $c$ into that travelling payload. The earlier fork has already left. Send a copy of $c$ back one hop. |
| 2 | At site eight commit $z\oplus c\oplus\hat h$, using the currently reported sign. A lost switch return gives no prediction. |
| 4 | At site four read the fixed, possibly inverted output $y$. |
| 8 | Its return reaches site eight. Feed only $z\oplus c\oplus y$ to the next decision. |

For a correct address the true route gives the same sign $h$ every time. For a wrong address independent balanced payloads give a fair comparison. The opportunity costs eight ticks to close. With new launches at the previous return tick, the withheld prediction is available by $8T+2$, before the withheld display at $8T+4$. The apparatus needs repeated independent packets, a bank of lines, a selector, address and reply carriers, a local clock, contacts, blanks and a record for the forecast. Distinguish abstract comparisons from elapsed time. The discrete law has no cost model for the energy of these gates or their reset.

**What an early copy can fake.** Duplicate the launch into another line before the switch. With a quiet switch this exactly reproduces the passive association even if the designated connection is removed. An independent switch makes the corrected comparisons fair for this impostor. At three nominated ports the [exclusion test](search.md) gives the following exact survival probabilities after 20 completed comparisons.

| Physical control | No switch | Private switch |
|---|---:|---:|
| Actual line | 1 | 1 |
| Duplicate prepared with the same original bit | 1 | $77/65536$ |
| Copy leaving just after the contact | 1 | $77/65536$ |
| Wrong payload slot challenged | 1 | $77/65536$ |
| Independent late output | $77/65536$ | $77/65536$ |
| Independent prewritten bypass | $77/65536$ | $77/65536$ |
| Early copy supplied with the switch value | 1 | 1 |
| Duplicate leaving immediately after the switch | 1 | 1 |

A copy made after the intervention shares the causal segment. One given tomorrow's setting in advance can compensate without using that segment. Under independence and timing constraints, successful exposure therefore narrows the possible paths. Exact identification of the downstream wire requires another intervention. Nor can this experiment certify whether the independent late output was determined earlier.

The [computation](carrier_study.py) compares the actual packed site updates against a separate endpoint calculation. For the feedback probabilities it enumerates all independent input possibilities at each port, propagates branch weights through the local receiver and evaluates an extra contact with no further learning. The count of a correct prediction in those records is unconditional, with an exhausted detector abstaining. The wide checks use deliberately structured payloads and the deadline from the independent experiment. They check delivery, not the prevalence of a route.

## How much private uncertainty must the observer supply?

Now grant the early rival arbitrary causal memory. The rival can see the chosen port and all earlier switches. It commits one bit $a$ before the **current** switch $c$ arrives. Absorb the public side of the comparison into $a$. The only new comparison is $a\oplus c$. Neither party has another private input correlated with the other's current preparation. Count every secret choice by the observer, including a private address schedule, in an initial uniform supply of $B$ bits. An equivalent supply of fresh fair bits is allowed. No fault is tolerated here. Still require zero false exclusion whenever any fixed port could have a constant sign. An arbitrary past-dependent rival is a different control from the simple fork above.

**Exact minimax value.** The smallest worst-case probability of leaving a false possibility after $T$ completed contacts is

$$
P[\mathrm{Bin}(b,1/2)<m],\qquad b=\min(B,\max(0,T-m)).
$$

**Time bound.** The rival may simply commit independent fair bits. Even if the controller has unlimited private information independent of these bits, the [first-passage argument](search.md) applies. An average over those commitments also implies a worst case at least as large.

**Private-state bound.** For $r\ge0$ define $f_r(0)=0$ and

$$
f_r(2^j)=\sum_{k=0}^r {j\choose k}.
$$

Use linear interpolation between successive specified sizes and $f_{-1}=0$. The slopes on the dyadic intervals are $2^{-j}f_{r-1}(2^j)$, nonincreasing by Pascal's identity. The first slope from zero to one is one. Hence $f_r$ is concave and splitting a group of possible initial states according to an observed public address can only increase the sum of its bounds.

An early rival can guess the next switch, committing the bit that would preserve the first sign on the selected port if the guess is right. On the first visit either reply supplies a reference. Each newly exhausted port therefore requires at least one wrong guess. Even if the controller reacts to the previous guesses, the rival can keep at least $f_r(N)$ of $N$ possible initial states within $r$ errors. To see this, condition on the public past and address, and suppose the next switch divides the group into $x$ and $N-x$ with $x\ge N/2$. Guess the larger group and use the induction hypothesis on the remaining rounds. The protected count is at least

$$
f_r(x)+f_{r-1}(N-x)\ge f_r(N).
$$

The sum is concave in $x$. At $N$ it equals the right side. At $N/2$ it also equals it by Pascal and interpolation for $N\ge2$. For a singleton the switch is known. With no remaining rounds the bound is trivial. Taking $N=2^B$ and $r=m-1$ proves the private bound. This proof assumes the rival knows the controller policy and can distinguish past branches. It never gives it the undisclosed state.

**Attainment.** Start each new port with a public zero switch. Thereafter use one previously unused private bit on that port per comparison until a contradiction, continuing the scan as needed. Each private comparison has conditional probability one half of a contradiction. If the detector is still live at $T$, at most $m$ first visits have been consumed. At least $b$ private comparisons must have been made. Survival requires fewer than $m$ contradictions among those $b$ draws. The lower bounds meet. The private resource measures how many equally weighted preparations are concealed, not their physical origin.

| Candidate ports | Required private bits for 1% risk | Earliest completed comparisons |
|---:|---:|---:|
| 1 | 7 | 8 |
| 4 | 17 | 21 |
| 16 | 47 | 63 |
| 64 | 156 | 220 |

At two ports and seven undisclosed bits, risk plateaus at $1/16$. Disclose the first three to the early supplier and this example plateaus at $5/16$. With full disclosure it reaches one. Repeating a previously revealed private sequence is a form of full disclosure. A calibrated mechanical delay cannot replace that missing independence in this game. The bound is specific to the stipulated causal interface and uniform supply.

[Independent decision recursion](capacity.py) partitions each remaining ensemble across public addresses, then across hidden switch values, lets the rival select either early reply, and recurses on both resulting public histories. [Results](capacity.json) also include uneven ensemble sizes, comparisons through real moving queues and a separate binary-tree search. The preloaded and fresh settings are coupled by their words. The simulated observer never inspects the full word.
