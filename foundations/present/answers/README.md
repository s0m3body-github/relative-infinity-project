# Can the same stored answers survive every order?

[Objective present](../README.md) · [Registered questions](protocol.md) · [Two-station counts](bellorder.json) · [Four-station checks](clusterorder.json) · [Receiver signal](../../../repo/publication/diligence/papers/cluster.md)

**All 24 orders can produce exactly the same four-station distribution.** If the simulator reuses the same private program and the same settings, the output words must nevertheless disagree across orders on at least 10.355% of the programs at some setting of the ideal linear cluster. Both statements can hold because an observer receives only one word per trial.

## What survives a change of mechanism?

| What the world supplies | Does a station have to go first? | Are answers open given the complete prior and inputs? | Distribution of one word |
|---|---|---|---|
| Stored response program | Yes, in this construction | No | Same |
| Fresh conditional draws | Yes | Yes, where branches have positive weight on both answers | Same |
| One fresh joint event | No | Yes, when more than one word is possible | Same |

The [three implementations and two-trial experiment](records.md) agree on the full table at both visibility levels. With a memory between trials the receiver can detect a particular kind of reuse. It cannot infer when the reused program first came into existence. This separates the [openness hypothesis](../../agency/shared/README.md) from both order and communication.

## Two different comparisons

Draw a deterministic program independently of the settings and schedule. When a station is called, it sees its own setting and the earlier transcript. Its answer becomes final. Identical prefixes must produce identical answers. The schedule represents which stations have already supplied information. Arbitrary permutations need not correspond to realizable inertial frames.

For settings $t$, compare the full words in station order for **one draw of the program** across every schedule. Let $d_t$ be the probability that these words are not unanimous. Minimize the maximum of $d_t$ over settings, or its uniform mean, or the probability that a program changes somewhere. The objectives can have different optimizers.

The [receiver calculation](../../../repo/publication/diligence/papers/bancal.md) instead holds two three-station distributions fixed, restricts the late pair to conditional local responses, and changes an early setting. It compares observable distributions. Here every order reproduces the **full** distribution and the settings stay fixed. Later stations may use earlier answers.

| Full cluster input | Least worst disagreement across orders | Least forced receiver signal under the late-pair restriction |
|---|---:|---:|
| Ideal | 10.3553% | 10.3553% |
| 80% visibility, 20% uniform noise | 5.7843% | 0% |

A hidden order and a joint draw can agree on the ordinary records. Seeing a disagreement between schedules would require physical access to a repeatable preparation, a retained program or some other distinguishing interaction. Independent fresh draws cannot implement this comparison by themselves.

## The two-station bound

Call the inputs $i,y$ and the output bits $u,b$. A win means $u\oplus b=iy$. The CHSH score $S$ gives an expected $2+S/2$ wins across the four settings. For each program take the two first-answer maps, one from each order. They win at most three settings, since the four required parities have odd sum. Where the orders agree, those maps give the actual answers. Each disagreeing setting can add at most one win. Even with many disagreements the gain over three wins is at most one per program.

At $S=2\sqrt2$ put $\lambda=\sqrt2-1$. The sum of the four disagreement probabilities is at least $\lambda$, and at least a fraction $\lambda$ of programs must change somewhere. Thus the worst and the uniform mean are each at least $\lambda/4$.

For the unbiased CHSH target, take a local table with one losing setting and a fair common flip. Choose that setting uniformly. With probability $\lambda$ have the later station correct the parity. This gives the target in both orders. The corrected part wins everywhere with unbiased outputs even if its losing setting is fixed in advance. One can therefore concentrate all disagreements on one setting or spread them evenly. The uniform mean remains $\lambda/4$.

The [enumeration](pair.py) uses four first-answer bits and eight later-answer bits. Of 4,096 programs, 16 never change. A separate set of 16 wins every setting in both orders. Eight of these change at one setting, eight at three. The two sets are disjoint.

## Four stations and the full cluster distribution

Use the [linear cluster state and measurement axes](../../../repo/publication/diligence/papers/cluster.md#the-linear-cluster-and-white-noise). Write $x,y,z,w$ for settings and $a,b,c,d$ for bits. Keep $B$ as one side of the two-station game. Group $A,C,D$ as the other side. Decode their input as $i=x(1-zw)$ and their bit as follows.

| Settings of $A,C,D$ | Decoded bit |
|---|---|
| $x=0$ | $a$ |
| $x=1$ and $z=w=1$ | $c\oplus d$ |
| $x=1$ and $z=0$ | $a\oplus c$ |
| $x=1,z=1,w=0$ | $a\oplus d$ |

Compare just $B,A,C,D$ with $A,C,D,B$. In the first order $B$ answers before seeing any other input. In the second the decoded bit is available before $B$. Each choice of one setting triple for $i=0$ and one for $i=1$ gives the same CHSH target with $y$. Disagreement of the decoded pair implies disagreement of the full word. This proves the same worst-case lower bound $\lambda/4$ and the same lower bound $\lambda$ on the fraction sensitive somewhere.

There are five setting triples for $i=0$ and three for $i=1$. Pair three distinct triples from the first group with the three from the second. These give three disjoint CHSH tests. The sum of the sixteen $d_t$ is at least $3\lambda$.

The [sequential construction](cluster.py) starts from first-answer maps $u_0,u_1,b_0,b_1$ and independent fair bits $h,k$. Store the pairs of answers

$$
A=(u_0,h\oplus u_1),\quad B=(b_0,b_1),\quad
C=(h,k),\quad D=(h,k\oplus u_0).
$$

On a program selected for correction, close each required parity when the last station needed for it is called. The full word depends on the order precisely at the chosen losing input $(i,y)$. The same two orders used for the lower bound catch all these disagreements. Spreading the losing input uniformly attains the least worst cost. Concentrating it on a single input with $i=1$ attains the least uniform mean **$3(\sqrt2-1)/16$**. In each construction the fraction sensitive somewhere is $\lambda$.

Checking a decoded parity alone would leave the full law undetermined. The [tests](test_cluster.py) expand all 256 Born probabilities with exact coefficients of $1$ and $1/\sqrt2$, and compare them with the [independent numerical projectors](../../../repo/publication/diligence/papers/scope.py). They check common prefixes and 2,688 distribution blocks covering 16 settings, 24 orders and seven component distributions.

## Why noise separates the costs

At visibility $\eta$, set $r=\eta/\sqrt2$ and $p=(1+\eta)/2$. For $z=w=0$, let $C,D$ answer first. They agree with probability $p$. Their common prefix is identical for the orders $C,D,A,B$ and $C,D,B,A$, and is independent of $x,y$. Conditional on either common bit $g$, the game on $a\oplus xg$ and $b$ has CHSH score $4r/p$. Applying the two-station lower bound within those branches gives the least worst disagreement

$$
\frac{\lambda_\eta}{4},\qquad \lambda_\eta=\max(0,2r-p),
$$

once the matching upper construction is supplied.

The [full law](cluster.py) is affine in the correlation scale $r$ and the common spectator parity mean $v=\eta$. The four components below already occur in the order checks. Their weights are nonnegative, sum to one and recover both parameters.

| Component | $(r,v)$ | Weight |
|---|---|---:|
| Both spectator parities reversed, independent $B$ | $(0,-1)$ | $1-p$ |
| Both parities satisfied, independent $B$ | $(0,1)$ | $p-2r+\lambda_\eta$ |
| Uncorrected local table | $(1/2,1)$ | $2(r-\lambda_\eta)$ |
| Corrected table with uniformly chosen losing input | $(1,1)$ | $\lambda_\eta$ |

Only the last component changes answers across orders. This proves attainment. At $\eta=0.8$ the [receiver minimum](../../../repo/publication/diligence/papers/cluster.md#the-linear-cluster-and-white-noise) is zero even though $\lambda_\eta/4$ is positive.

## Reproduce

From the repository root with Python, NumPy and SciPy, run

```sh
python3 -m unittest foundations.present.answers.test_pair foundations.present.answers.test_cluster foundations.present.answers.test_records
```

The [original protocol](protocol.md) proposed retaining or revealing a program across trials. The [follow-up](records-plan.md) adds an explicit latch, an alternative repeat coupling and disclosure of B's first table. [Exact results](jointrecords.json) · [Full reproduction](../../agency/shared/runs.md). These are mathematical simulations. They establish neither an objective present nor a hidden memory in a real apparatus.
