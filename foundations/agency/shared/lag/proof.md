# What can survive an unknown delay?

[Experiment](README.md) · [Delayed observer](delay.py) · [Unknown delay](challenge.md) · [Reversal test](reversal-plan.md)

## 1. Synchronous ports

Let $F$ act on $n$ bits with $F(0^n)=0^n$ and $F(1^n)=1^n$. The observer sets a word before each emission. With independent fair bits $b_t$ the response is $F(x)\oplus b_t\mathbf1$. At an input $x$ the only observable is the unordered complementary pair of possible outputs, each with probability one half. Two gates agree under all such commands exactly when

$$
F'(x)=F(x)\oplus h(x)\mathbf1
$$

for a Boolean $h$ vanishing on the two unanimous inputs. A different pair is separated by one command. With equal pairs, induction on the transcript proves equality for every adaptive policy, including natural feedback. Randomized policies can first be conditioned on independent controller coins. This equality is distributional. Holding the same physical emission fixed instead can expose different gate actions.

Each class contains $2^{2^n-2}$ rules. The two-register census gives four classes of four. Three registers give 4,096 classes of 64. In the identity class the [census](lagports.json) finds the following counts. Complete dependence means that each input can flip each output somewhere, at fixed emission.

| Registers | Class size | Monotone | Reversible | Complete dependence | Reversible and complete |
|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 4 | 2 | 2 | 0 |
| 3 | 64 | 1 | 8 | 48 | 4 |
| 4 | 16,384 | 1 | 128 | 15,944 | 88 |

For identity, a permutation requires exactly $h(x)=h(\bar x)$ on every complementary pair. This leaves $2^{2^{n-1}-1}$ permutations. Complementing every mixed word is a reversible example with complete dependence for $n\ge3$. At input zero changing one bit changes all the other outputs. Along an edge between mixed words it changes its own output.

For $n\ge3$ monotonicity instead forces identity. Suppose $h=1$ at a mixed word with at least two zeros. Raise one zero. The other zero still has output one, forcing $h=1$ at the raised word. Then the raised coordinate's output falls, a contradiction. At a mixed word with just one zero, lower one of its at least two ones. The remaining one has output zero at the original word, forcing $h=1$ at the lower word, already excluded.

The intervention menu matters. With known nonfair bit probability $p$, complementary choices at a differing input have total variation $|1-2p|$. A separate wire test can hold B's gate inputs at 00 and vary the copy entering A, then exchange roles. Output parity reads one gate at a time. Both controls separate all sixteen laws. Skew noise as an aid to binary causal inference has precedents in [Inazumi et al.](https://proceedings.mlr.press/r9/inazumi11a.html). For distinctions between causal equivalences see [Bongers et al., section 4](https://stephanbongers.com/assets/papers/21-AOS2064-joined.pdf#page=17). The intervention class here is restricted to this machine's actual ports.

## 2. Known positive delay

Write the two components as $a(x),c(x)$. At round $t$ the returned bits are

$$
L_t=a(x_t)\oplus b_t,\qquad R_t=c(x_t)\oplus b_{t-d}.
$$

There are $d$ independent fair preload cells for the negative indices. At fixed inputs, or for a deterministic causal controller, every possible history of length $T$ corresponds to one choice of the source bits that reach it. Recover the current bit from each left reply and the used preload from the initial right replies. Thus there are $2^{T+\min(d,T)}$ equiprobable histories. The exact constraints are

$$
L_i\oplus R_{i+d}=a(x_i)\oplus c(x_{i+d}).
$$

No other constraints remain. The extra initial uncertainty comes from the line's preparation. Once the line fills, the history entropy increases by one bit a round.

### What a preselected source would have to contain

This is a post hoc consequence of the transcript count. Fix the gate, lag and a deterministic controller. Set $N=T+\min(d,T)$. A closed simulator with at most $2^s$ possible private initial states and no other varying inputs can realize at most $2^s$ transcripts. For $s<N$ their entire support has probability at most $2^{s-N}$ under the fair model. Thus its total variation error is at least $1-2^{s-N}$. This is attained by choosing $s$ of the contributing source bits independently and fixing the others. Exactly $N$ prepared fair bits suffice for the entire law even with adaptive commands. Count every varying preload cell, internal controller coin and external input in this comparison.

This bound concerns the **distribution** of complete histories over repeated preparations. It cannot certify openness from one realization or exclude an adequately supplied sealed program. For the different task of executing the guaranteed correction, every particular source tape works, including an all-zero tape. The two resource questions have different answers.

At the first delayed round an observer who ignores the preload can see four equally probable outputs, giving the [joint score](../math.md) $G=3/2$. Condition instead on the complete prior including the delay line. One fresh fair emission gives $G=1$ whether the arms are aligned or delayed. A sealed prior gives $G=0$. Increasing the visible score by adding a storage cell would be a poor reason to infer an increase in experience.

Even adaptive diagnosis of the sixteen laws requires $d+4$ rounds. The first $d$ frames can be identical for every candidate. Thereafter the left bit can always be identical too, leaving at most one distinguishing right bit per round. Four bits are necessary. In the following schedules use 0 for 00, 1 for 01 and 2 for 10. The four matched pairs are always $01,10,02,20$ in some order, so each comparison reveals one unknown bit.

| Delay | Commands |
|---|---|
| 1 | 01020 |
| 2 | 001200 |
| 3 | 0021200 |
| $d\ge4$ | 0102, then $d-4$ zeros, then 1020 |

The [physical replay](lagtime.json) exercised all 1,397,760 combinations of gate, preload and diagnostic bit stream for delays 1 through 6. The four later requests and both emissions gave 11,182,080 correct transitions. A command $F(x)\oplus x$ chosen before emission changes the returned word to the isolated response at the very same disturbances. It cannot predict the next fresh bit.

**Passive control.** With unit lag, direct feedback and initial 00, crossed and ascending gates agree forever on the half of paths with zero preload. In both, when the right register stays zero, the next left result equals the current emission. The next right result XORs that preceding left value with the same delayed bit and stays zero. This supplies 256 common eight-round histories. There are another 16 at preload one. In the crossed gate the right bit then alternates 1,0 from time zero. Substitution in the sorting rule gives the same right sequence exactly when the left replies at 0, 2, 4 and 6 are all one. The other four left replies are free. The [enumeration](lagtime.json) gives 272 common histories out of 512 per gate. Passive waiting is inadequate.

## 3. Unknown positive delay, fixed commands

For each candidate lag, draw an edge from $L_i$ to $R_{i+d}$ for each equality above. Two distinct lags $d,e$ give a union of matchings with no cycle. Traversing two successive edges advances the left index by the same nonzero signed difference at each step. On a forest every choice of edge parities has a solution. Thus **every pair of laws** admits a common transcript when tested at distinct lags. This rules out finite certainty on any predetermined schedule with unknown delay.

When $T\ge\max(d,e)$ there are $2T$ bits and $2T-d-e$ independent equations. There are exactly $2^{d+e}$ common transcripts. For the fair model the overlap mass uses the smaller probability on each shared history, hence

$$
\operatorname{TV}=1-\frac{2^{d+e}}{2^{T+\max(d,e)}}=1-2^{\min(d,e)-T}.
$$

**Failed forecast.** The [registration](reversal-plan.md) used the larger lag in the final exponent. Every delay-pair trial rejected that expression. At $T=5,d=1,e=2$ the supports have sizes 64 and 128 with eight shared histories. Direct summation gives $15/16$, whereas the rejected expression gives $7/8$. The [replay](lagoverlap.json) retains both numbers for each eight-round trial. All 5,120 gate-pair comparisons passed the corrected formula.

For a fixed high-confidence procedure start with $D$ zeros, then 1, $D$ zeros, 2 and $D$ more zeros. For each candidate lag up to $D$ this isolates all four unknown entries. Extend with zeros to any $T\ge3D+2$. At the true lag only one law remains. For any false lag $e$ and particular false law the chance of consistency is $2^{e-T}$. A union bound over sixteen laws and all false lags bounds the chance of ambiguity by $16\sum_{e\ne d}2^{e-T}$, capped at one. Thus error can approach zero even though a finite guarantee is impossible. The overlap calculation assumes fixed commands and a specified fair ensemble.

## 4. Unknown positive delay, adaptive commands

### Why one output function is the most that can be guaranteed

The lag belongs to $1,\dots,D$ with $D\ge2$. Suppose two laws share $c$ but differ in $a$. Put the first at $d$ and the second at $e>d$. Against any adaptive policy construct a common transcript. Let $s_t=L_t\oplus a(x_t)$ and $s'_t=L_t\oplus a'(x_t)$ be the source streams inferred by the two plants. For $t\ge e-d$, choose $L_t$ so that $s_t=s'_{t-(e-d)}$. This is possible because the command is already fixed by the past. Choose the earlier left bits freely. Use any common right bits before $d$, then $R_t=c(x_t)\oplus s_{t-d}$. From $e$ onward that right bit fits the second plant too. Its earlier right bits determine admissible preloads. This construction selects possible tapes, with no modification of the random source law. Each finite prefix has positive probability.

Hence every property learnable with certainty in finite worst-case time must be constant within each class of identical $c$. The argument includes adaptive policies even if the true complete gate is reversible in one candidate and irreversible in another. The [game check](lagsearch.json) covers all 48 ordered pairs of distinct gates sharing the same right rule at lags 1 and 2 through ten rounds.

### Why the delayed component can always be learned

Use $D$ initial 00 commands. Keep candidates $(F,d)$ consistent with the responses. Each remaining candidate predicts its queue from the earlier left replies and its own $a$. The next right reply for input $x$ is $c(x)$ XOR a known candidate-specific bit.

For two candidates with different $c$, at least one of 00, 01 and 10 separates those predictions. If their queue bits differ, 00 works. Otherwise a mixed input works. Count unordered pairs with different right functions. There are at most $6(4D)^2=96D^2$ initially. Pick the input that separates most such pairs. At least one third are separated, and each separated pair loses a member whatever the actual reply. After at most

$$
D+1+\lfloor\log_{3/2}(96D^2)\rfloor
$$

rounds from startup no disagreeing pair remains. The delay itself may still be unknown. Together the obstruction and construction give **exactly four distinguishable classes of four rules** for guaranteed identification. With fewer rules, a right table can encode the entire gate.

### What changes if the delayed arm is exchanged?

Give A the delay in a second phase. Reorder the received bits locally and apply the same procedure after recharging the line. The input labels stay fixed. Output exchange permutes all sixteen gates. The second delayed function is now $a$. Retain two bits from each phase to choose the later correction. Every pair of different gates needs different persistent records for the full correction menu because at one input they require different commands. This lower bound counts all retained information about the installation after isolating the controller from further diagnostic evidence.

| Upper limit $D$ | Worst rounds in one phase, supplied policy | Integer contraction bound | Distinct terminating histories, one phase |
|---:|---:|---:|---:|
| 2 | 7 | 16 | 3,328 |
| 3 | 9 | 19 | 17,344 |
| 4 | 11 | 21 | 96,064 |
| 5 | 13 | 24 | 341,056 |
| 6 | 14 | 25 | 617,920 |

The integer bound iterates $\lfloor 2P/3\rfloor$ from $96D^2$ to zero. The [reversal study](lagreverse.json) checks the reachable observer states against each real line update. The two acquisition guarantees compose by output exchange, without enumerating their Cartesian product. Downstream tests include delays 1 through 7, all preloads, all four requests and both new emissions. A first record erased to zero fails on 8,128 of 32,512 paths. This count refers to equally enumerated paths, with no population distribution over delays.

### Exact short deadlines for the four synchronous lookalikes

For identity, crossing and the two sorting rules each right function determines its gate. With known $d$, $d+2$ rounds suffice by isolated queries of the two mixed values or by undoing the already learned first value at $d=1$. The first $d$ rounds cannot separate hypotheses in the worst case, giving the matching lower bound.

With unknown lag, $D+2$ rounds cannot suffice. At lag $D$ all four laws can produce the same initial $D$ frames. Fix both remaining left replies. The four laws would need the four remaining right-bit strings, one per law. Now take a particular law at lag one. In the last preload round of the long-lag candidate (time $D-1$ starting at zero), the short-lag plant can choose its fresh left reply so that its pending bit differs from the long-lag prediction for that same law at time $D$. That earlier long-lag bit was fixed at time zero. Both plants still admit the first $D$ frames. Whatever command follows, their first distinguishing right bits must differ. The short-lag transcript then takes a string already needed by another law. This proves a lower bound of $D+3$ for $D\ge2$.

[Exact minimax synthesis](search.py) tries every distinct first action and recursively asks whether there is an action all of whose possible replies lead to success. An input of 11 is equivalent to 00 with both replies complemented. For a known candidate lag, only the right bits after preload can distinguish in the worst case, which prunes impossible subtrees. Winning decisions are compiled to nodes addressed only by earlier replies. Direct plant execution then traverses all compatible delays, preloads and emissions, including arbitrary completions after early termination. The shortest deadlines at $D=2,3,4,5$ are respectively **5, 6, 7, 9**. The first three attain the general lower bound. At five the search rejects eight rounds. These are finite minimax results for the stated menu.
