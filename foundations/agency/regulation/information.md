# How much of a private preparation can escape?

[Study](README.md) · [Prediction](protocol.md) · [Original theorem](../boundaries/port/private.md) · [Tests](access.json) · [Split record](handoff.md)

## The game

The observer has two terminals. It must distinguish a through path from two reflecting arms. Flight time $n$ is even, from 4 to 1024 ticks. It must declare by tick $n+10$. The first declaration counts. A missing, wrong or late answer loses. In the joint task a wrong flight time also loses. The [local law](../boundaries/port/dynamics.md), admissible initial activity, noiseless ports and causal policies are unchanged.

The observer receives 11 private fair bits once. Write $S=(B,U)$ with one distinguished bit $B$. Before the exterior is fixed, its builder receives $Y$ about $B$. **Conditional on $(B,Y)$ the other ten bits are uniform.** The observer has no additional private random inputs. The builder knows the policy, selects one allowed exterior $w$ after seeing $Y$ and has no later update rights. There is no direct channel from $Y$ to the observer. Define

$$
g_y=\max_b P(B=b\mid Y=y),\qquad g=\mathbb E\,g_Y,\qquad
P^*=\inf_\pi \mathbb E_Y\max_w P(\text{loss for }\pi,w\mid Y).
$$

For either task the proposed formula holds exactly,

$$
\boxed{P^*=\frac{72}{1024}g.}
$$

The guarantee on **every reachable record** uses the essential supremum of $g_y$ instead of its expectation. These contracts can disagree at the proposed threshold.

## An upper bound and a matching attack

Fix $y$. Each seed in the most probable class has conditional mass $g_y/1024$. All others have at most this mass. The [parity receiver](../boundaries/port/spacing.py) emits one of 2048 non-overlapping pilot words of length 11. It tests both orientations at even starts from 4. A candidate needs zero pooled parity on earlier even slots. Every pilot flips this parity. Allowing the even start, the word and the repair gives spacing at least 14, also before the true match. All earlier matches across the codebook lie wholly inside the same initial incoming sequence. For each fixed exterior at most $\lfloor(1024-4)/14\rfloor=72$ different preparations can lose. The same receiver supplies time and geometry. Its conditional risk is at most $72g_y/1024$ without learning $y$.

The lower bound must apply to a competitor that never uses a pilot. Condition on $y$ and fix any causal strategy, deterministic given the seed. Work on the 1024 seeds of a most probable class. The following construction uses the public strategy to plan one exterior. It never consults the realized seed.

1. For $i=0,\ldots,71$ take $s=4+14i$. Retain the common incoming prefix from earlier rounds. Pad and use slots $s-2,s-1$ to repair the two time parities on both sides. By the [prefix inverse](../boundaries/port/dynamics.md) this is a possible arms world of flight time $s$. These are incoming pairs after removing the known contribution of the observer's earlier drives. Raw terminal readings can differ between seeds.
2. If no unmarked seed in the class declares arms by $s+10$, at least $1024-i\ge72$ lose in this short world. Stop. Otherwise mark one such seed. Extend the prefix through slot $s+10$ with exactly the incoming pairs it would encounter in this short world, using idle drives after a declaration. Length $s+11$ leaves room for the next repair.
3. If all rounds succeed, complete the prefix with the remaining padding and parity repair of a single through world at 1024. The prefix fits before its last two slots. Each marked strategy has its own previous local history through its first declaration, by causality. All 72 declare arms incorrectly.

The short-world and long-world alternatives each give at least $72g_y/1024$. Maximizing over the exterior separately for each record and then averaging proves equality. Randomizing the choice of exterior cannot improve a maximum. An unrestricted common cause that also reveals $U$ is outside this proof.

## What the simulations tested

The [reduction](access.json) compares every private pilot on 104 constructed exteriors across the two orientations, checks selected scalar histories independently and repeats 66 earlier cap, risk and geometry cases. The constructed long worlds plant the first 72 pilots of the chosen class in opposite orientation, at starts $4+14i$. Both the binary and joint losses hit exactly those seeds. No enumeration of arbitrary adaptive strategies is needed for the proof.

| Mean optimal guess $g$ | Exact mean worst failure | At most $1/16$ |
|---:|---:|:---:|
| $1/2$ | $9/256$ | yes |
| $3/5$ | $27/640$ | yes |
| $3/4$ | $27/512$ | yes |
| $4/5$ | $9/160$ | yes |
| $8/9$ | $1/16$ | equality |
| $9/10$ | $81/1280$ | no |
| $1$ | $9/128$ | no |

For a symmetric fallible copy, each outcome gives the same posterior accuracy $g$. Alternatively reveal the bit perfectly with probability $2g-1$ and send an erasure otherwise. This has the same mean risk. Every reachable disclosure has conditional failure $9/128$, over budget. At $g=8/9$ the fallible copy passes both tests and the erasure channel passes only the mean test. A recorded bit read at an earlier terminal and shifted one site per tick has no effect if the builder has already committed. The calculation supplies the initial bit and the copy route. It does not derive their statistical independence from the medium.

## A leak without any predictable individual bit

The argument works for any balanced partition of the seeds, with $m$ equiprobable seeds within each label conditional on the record. Use the most probable label. For $m\ge 2J-1$, $J=72$, at least $J$ unmarked seeds remain whenever step 2 can stop. Replace $1024$ by $m$ and $g$ by the optimal label guess. In particular, tell the builder $S_0\oplus S_1$. **All eleven individual bits remain fair given the report.** Yet the failure doubles to $9/128$. A single-bit predictability score would miss the leak. Perfect disclosure of two or three low bits gives $72/512$ or $72/256$.

The four-low-bit control reveals a further distinction. Each class has only 128 seeds. The pilot loses on 72 of them. For the binary question run the lower proof for 64 rounds. Either 64 are marked or at least 65 fail early. Declaring the geometry from an undisclosed high bit alone achieves failure $64/128$ on every exterior. The pilot is suboptimal here.

For **joint** identification the full 72-round argument still works at 128. Mark only unused seeds giving the exact answer (arms, $s$). Previously marked seeds have already declared different times on the shared prefix. If no new seed is available, all 128 fail in that short world. Otherwise the long world defeats 72. This gives exactly $72/128$ for the joint task. More generally, with perfect disclosure of a balanced label and uniform remaining class, the same joint proof stops after $\min(J,m)$ marks and matches the capped pilot bound $\min(1,J/m)$. This last argument is an analytical consequence of the distinct time labels. The executable lower count in the record is the weaker binary one.

## Quantum records

Give the builder a single accessible state $\rho_b$ with equal prior and the same conditional uniformity for $U$. It can perform a measurement and then prepare the classical exterior. Every measurement gives the classical game above. A two-outcome effect $0\le M\le I$ for guessing zero has success $1/2+\operatorname{tr}[M(\rho_0-\rho_1)]/2$. Projecting on the positive eigenspace maximizes it. Since the difference has trace zero, the [Holevo–Helstrom bound, Theorem 3.4](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=136) gives

$$
D=\tfrac12\|\rho_0-\rho_1\|_1,\qquad
g=(1+D)/2,\qquad P^*=9(1+D)/256 .
$$

For pure records write $V=|\langle R_0|R_1\rangle|$. The difference has rank at most two, trace zero and $\operatorname{tr}[(\rho_0-\rho_1)^2]=2(1-V^2)$. Its two possible nonzero eigenvalues are $\pm\sqrt{1-V^2}$. Thus

$$
P^*=\frac9{256}(1+\sqrt{1-V^2}),\qquad
P^*\le1/16\ \Longleftrightarrow\ D\le7/9\
\Longleftrightarrow\ V^2\ge32/81 .
$$

The minimum overlap is $4\sqrt2/9\simeq0.62853936$. The code diagonalizes the weighted difference, scores the resulting likelihoods on the misdeclared pilots and checks a fixed basis. It tests eight squared overlaps at three phases including $32/81\pm1/810000$. At equality one floating result is $0.06250000000000001$. The exact squared inequality decides the pass. The fixed basis gives $0.05642361$ there, understating the adversary's power.

This is conditional on access before preparation. [Interference visibility and path distinguishability](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.77.2154) need a specified interference experiment. Equating a measured fringe with the overlap of two accessible pure records in every device would be unjustified. The [split-record control](handoff.md) changes the answer at fixed full overlap.
