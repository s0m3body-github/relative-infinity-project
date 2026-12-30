# How many fault positions must be checked together?

[Overview](README.md) · [Earlier independent fault result](../finite/noise.md) · [Position protocol](orbit-plan.md) · [Calibration protocol](degree-plan.md)

**For this 32-slot test, four slots suffice and three can fail. If the total count law is also known, three suffice and two can fail.** This is an order of exact joint calibration, not a number of trials. Measuring very rare joint events would be a separate problem. A [blind intervention](probe.md) avoids that requirement.

Use 25 early and 25 late reports of a fair binary type with independent error $1/8$. The fixed reference ignores all returns. Score the event that the two majorities differ, with probability $p_0=0.00000433071232$ in that reference. During the intervening $n=32$ slots, let $F$ be the set of positions where the ordinary echo inverts the emission, with nominal marginal probability $e=1/100$. A writer can request either sign after each emission or abstain. A request replaces the ordinary return on an independent delivery opportunity, of probability $r=1/4$. The whole fault set is independent of the opportunities and of the writer and device innovations. Only the returned sign reaches the device.

Ask whether a commanded reversal probability $q\ge0.99$ forces a passive reversal probability $p>p_0$, allowing arbitrary causal feedback through this interface. A check of order $t$ matches the independent law on every specified set of at most $t$ positions. Equivalently, every nonempty $S$ of size at most $t$ has $P(S\subseteq F)=e^{|S|}$. Inclusion and exclusion recover the other bit patterns.

## Preserve every count and every pair

Draw $K$ from the full binomial law with parameters $32,e$. For a concrete way to place those faults, start with the first $K$ labels of $0,\ldots,31$. Regard a label as five bits. Choose one of 992 permutations uniformly by applying zero through 30 powers of the following map, then adding a uniform five-bit label by XOR.

```python
def turn(x):
    return ((2*x) % 32) ^ (5 if x >= 16 else 0)
```

This linear map cycles the 31 nonzero labels. To send a specified ordered pair of distinct labels to another pair, match their XOR differences by a unique power. Translation is then forced. Thus every position and every pair has the correct inclusion probability **even conditional on the count**. This is a small example of [limited independence for permutations](https://arxiv.org/abs/1201.4960).

Across all weights only 19,224 sets are possible. Let the device store its discrepancy positions $D$ and reverse once if $D$ falls outside that list. Ordinary returns never do, so the complete passive emission law is exactly the fixed reference. Have the writer oppose every emission. Now $D=F\cup O$ for the opportunity set $O$. Its size still has the binomial law at $e+(1-e)r$, because given $K$ each of the $32-K$ clean slots independently joins. Its arrangement carries the signal.

Write $N_{kj}$ for the number of legal sets of size $j$ containing a particular legal starting set of size $k$. The maps form a group, so this number is constant at fixed $k,j$. The probability of staying legal given $k$ is $\sum_{j\ge k}N_{kj}r^{j-k}(1-r)^{32-j}$. We also counted supersets separately for **every** possible starting set. Average over $K$, complement and apply the [majority error formula](window.md).

| Placement and same recognition rule | Passive reversal | Commanded reversal |
|---|---:|---:|
| Natural list | 0.000433% | 99.10163% |
| List beginning at zero then cycling from one | 0.000433% | 99.01552% |
| Natural list followed by a private uniform shuffle | 0.325461% | 99.10181% |
| Natural list, perfect instead of quarter delivery | 0.000433% | 0.000433% |

In the last row every position differs and that is a legal set. This failure concerns the specified writer. [Incidence tables and controls](orbit.json)

Shuffling the **prepared faults** before they act makes every set equiprobable at fixed count, restoring the independent law exactly. It requires storing or scheduling the fault pattern and supplying independent random placement. Rearranging reports after the fact cannot change the device. If the device learns the permutation $\pi$, it can classify $\pi^{-1}D$ instead. Inverse permutation preserves the law of the independent opportunities, restoring the original counterexample. Charge the timing, comparison, 32 discrepancy flags and recognition logic in addition to the fault generator.

## Preserve triples alone

Alternatively place faults uniformly conditional on a different $K$. Use these four masses.

| Count | 0 | 1 | 2 | 32 |
|---|---:|---:|---:|---:|
| Probability | 145827/200000 | 693/3125 | 3069/62500 | 1/1000000 |

For $j=1,2,3$, $\mathbb E\binom Kj=\binom{32}j e^j$. Every triple is therefore correct, yet all threefold inclusions come from the all-fault atom. Reverse only on counts 3 through 31. This gives exactly the fixed passive law and **99.47583%** commanded reversal by the same opposing writer.

## An upper limit on hiding the effect

Let $f(S)$ be the chance of public reversal if the device receives discrepancies exactly at $S$, using its own current emissions to specify returns. Its other randomness has the usual law. Then $p=\sum_S P(F=S)f(S)$.

When $F$ is empty and $|O|\le3$, any realized discrepancy set lies inside $O$. Even an adaptive choice cannot cause an event unless at least one of the forced histories with $S\subseteq O$ would cause it on that tape. The union bound gives

$$
1-q\ \ge\ P(F=\varnothing)\left(H_0-\sum_{j=0}^3 H_j\sum_{|S|=j}f(S)\right),\qquad
H_j=\sum_{i=j}^3\binom{n-j}{i-j}r^i(1-r)^{n-i}.
$$

Choose positive $L_j$ with $P(F=\varnothing)\ge L_0$ and let $D_0$ bound the sum of $[L_{|S|}-P(F=S)]_+$ over $|S|\le3$. Dividing by the empty-set probability and using $0\le f\le1$ gives

$$
p\ \ge\ \max\left(0,\frac{H_0-0.01/L_0}{\max_{j\le3}(H_j/L_j)}-D_0\right).
$$

* Four-slot checks give $L_j=e^j[1-(n-j)e]$ by subtracting all ways to add one more fault. Here $D_0=0$.
* With triples, keep these values through $j=2$ and use $L_3=e^3$. Each exact triple has mass at most $e^3$, so the total deficit is $\binom n3e^3-P(K=3)$. Only one extra count probability is needed. A complete histogram also gives the stronger $L_0=(1-e)^n$.
* With uniform triple and lower inclusions conditional on each binomial count, use $L_j=e^j(1-e)^{n-j}$, $D_0=0$.

| Calibration | Guaranteed passive reversal, rounded |
|---|---:|
| All four-slot marginals | 0.199531% |
| Triples plus probability of exactly three | 0.155627% |
| Triples plus histogram | 0.180151% |
| Conditional triples plus histogram | 0.228301% |
| Independent positions, earlier likelihood bound | 0.281902% |

Each exceeds the fixed reference. The **minimum order** follows by combining the exclusions with the two failures. The numerical floors need not be sharp. Neither order statement extends automatically to other lengths, gate rates, information leaks or targets.

[Calibration sensitivity](degree.json) also allows relative error $t$ on the inclusion probabilities and used count cells. Subtract the inflated one-more-fault probabilities from the reduced inclusions. For triples with a count cell retain nominal $L_3$ and allow the conservative deficit $\binom n3 e^3(1+t)-(1-t)P_{\rm nominal}(K=3)$. At 20% tolerance this bound becomes uninformative for triples plus histogram. Our first implementation inflated both the deficit and the triple weight in the denominator, sometimes strengthening a conservative certificate as the tolerance grew. Seven parameter slices failed the monotonicity check. The corrected calculation fixes that weight and [tests the ordering](test_degree.py). Zero-tolerance predictions were unchanged.
