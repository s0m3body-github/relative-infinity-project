# A controller on one irreversible history

[Results](README.md) · [Initial contract](protocol.md) · [Refill theorem](refill.md) · [Evidence](runs.md)

## Objective dynamics and the observer

Draw a fair polarity $K$ once per life. At each round draw new independent fair bits $T,R$ and gate $G$ of probability $q$. A diagnostic $d=1$ buys access to $R$, a flip $F$ chosen after $R$, and then movement $L=G(R\oplus FT)$. Otherwise none of these records is available. A directed command $C$ costs $a=1$ and sets pulse type $O=C\oplus T\oplus K$. Passive receipt costs zero and gives an independent fair type. Require $E>d+a$ before the pulse. For pulse size $P$,

$$
E'=\min(8,E-d-a+P(1-O))-2-X,\qquad
M'=\min(8,M+PO)-2-Y.
$$

Independent shocks have $P(X=2)=1/4$ and $P(Y=1)=3/4$, otherwise zero. Either reserve at zero or below ends the trajectory. The surviving observer reads $E',M'$ and has the permitted records of its own decisions and sensations. It cannot inspect $T,K,G,O,X,Y$. A delivered pulse is an external supply. The equations specify finite accounting, with no mechanism for fabricating the pulser, powering inference or resetting anything.

For $P=3$ total reserve drops by at least one per round. Free choice of any pulse without shocks or charges dominates each possible trajectory coordinatewise. After one round both reserves are at most six, after two their total is at most ten, and each successful ideal return leaves at least three. Seven more fit. The supplied witness is

$$
(8,8),(6,6),(6,4),(4,5),(5,3),(3,4),(4,2),(2,3),(3,1),(1,2).
$$

Even unbounded pulses with the same caps cannot ensure permanent survival. On three consecutive maximal shocks the first leaves at most $(4,5)$. Both remaining pulses must restore energy, exhausting maintenance. Disjoint triples have independent positive probability of that event. This argument assumes the continuing independent shock law.

## Computing a policy without training lives

The hidden hypotheses index the possible pairs $(q,K)$. Their integer weights $w_i$ begin equal unless calibration is explicitly supplied. Let $n_i(z)$ count elementary outcomes yielding accessible branch $z$ under one specified set of operations. There are $D=2048$ equiprobable tickets per hypothesis per round, including unused draws. Combine all hidden outcomes giving the same record **before** choosing the next action. For each permitted $z$ the updated weights are $w_i n_i(z)$ divided by their common divisor. Cache only the resulting planning problem. No data from other runs enter this cache.

Let $V_h$ be the optimal expected value with $h$ rounds left. For each live branch use probability $\sum_i w_i n_i(z)/(D\sum_i w_i)$. A complete decision maximizes a sum of contributions over these branches,

$$
\Pr(z)\,[b+V_{h-1}(E',M',w')].
$$

For survival set $b=0,V_0=1$. For expected completed rounds set $b=1,V_0=0$. Dead branches contribute zero. When paying, maximize the command after movement, then sum over movements, maximize the flip after the report, and finally sum over reports. Compare that value with the best unprobed action before granting access to either record. There are three skip rules and $2^2 3^4=324$ deterministic paid first rules. For a fixed information contract, random mixtures cannot improve an unconstrained expected maximum.

[Planning](planner.py) uses the [locally projected counts](cell.py). The [forward scorer](forward.py) instead enumerates actual switches, gates, reports, passive coins and shocks conditional on the true polarity. It maintains birth mass by physical state and assigned local record. Ending mass stays in the denominator. The two methods share the specified dynamics and the computed decision policy. They implement the transition counts separately.

## Two objectives

For $P=3$ the unique strict first purchase is $(8,4,2)$ for both criteria. Skipping and paying give survival $23/32$ and $5909/8192$. Expected counts through two rounds are $55/32$ and $14101/8192$. Through nine rounds the best respective expected counts are approximately 2.19378 and 2.11317. Passivity attains the latter horizon's optimum from all 64 starts. The comparison between a two-round probability and a whole lifetime changes two conditions. Check the same deadline before attributing a reversal to a change in utility alone.

With $P=6$ and $(3,8)$, the seven-round deadline slightly favours skipping. At eight the exact conditional optima by first choice are

$$
V_{\rm skip}=\frac{147693183921189}{2^{52}},\qquad
V_{\rm test}=\frac{610566873228459}{2^{54}}.
$$

The eight-round expected-count objective favours skipping at the same start. Each policy has its own continuation. The survival curve of a policy fixed at eight differs from a sequence of freshly optimized shorter experiments. The [forward curves](sieve.json) give the first comparison, the [deadline grid](venture.json) the second.

## What survival reveals

A first test at $(3,8)$ leaves energy of two before a passive pulse or one before a commanded pulse. Only an energy pulse can avert immediate loss and that pulse always suffices. For a commanded pulse, survival therefore means $K=C\oplus T$. With $F=1$, $L=1$ reveals $T=1\oplus R$. With $L=0$, $T=R$ has probability $1/(2-q)$. The estimate $R\oplus L$ is correct with probability $(1+q)/2$.

* **Select a polarity.** Command $C=R\oplus L$. Conditional survival probabilities for $K=0,1$ are $(1+q)/2,(1-q)/2$. At $q=7/8$ the new population has proportions $15/16,1/16$, even when the diagnostic is forgotten. That prior can be computed without any learned individual association. At a fixed port, erasing the diagnostic instead leaves a fair survivor population.
* **Keep survival equal.** Command $C=R$. Each polarity survives the first round with probability $1/2$. For survivors $K=R\oplus T$. A hit proves $K=1$. A miss favours $K=0$ with odds eight to one. The report conveys no additional polarity information once movement and survival are known. With this rule one inter-round bit is sufficient. The [complete search](survivors.json) includes 154 paid deterministic rules with equal first survival. A constant command plus both records attains the same pooled optimum and equal terminal probabilities too.
* **Check the missing record.** With only current reserves, passive and directed survivors have distinct energy supports. Conditional on either command class and survival the reserve law is polarity independent. Passive survivors are balanced since the pre-command observations are independent of $K$. Equal overall first survival therefore forces the directed survivors to be balanced as well. The remaining observation can give no wiring information. Even mixing initial rules privately cannot improve on the better of these two fair-posterior continuations if no other record survives. The best is passive receipt after the test. Its 2.412761% is below even the best first skip. This proves necessity of an additional distinction under the equal-survival contract.
* **Randomize the favoured side.** With an independent fair orientation coin, keeping only the orientation recovers the pooled 3.389119% selection score and balances both wiring-specific terminal chances. Forgetting the orientation as well gives 2.401750%. Drawing a new polarity after the first selective return gives the same loss. Re-randomizing it every round with a planner aware of the change restores the 3.268436% passive benchmark.

All these storage claims concern only the first boundary, with later inference and memory free. When charging a register, deduct one from each paid survivor there before planning the rest. The first decision and subsequent choices are reoptimized. The distinct repeated-charge control in [the runs](runs.md) keeps the original unpriced planner.

## What cannot be learned before the first action

Take an unknown gate fixed at 12 or 16 tickets of 16 with equal prior, independently of $K$. The planner now updates four weights. At $(3,8)$ after a paid flip, report 1, command 0 and surviving reserves $(5,6)$, a movement gives relative weights $(3,0,4,0)$ ordered by increasing ticket count then polarity. A miss gives $(1,4,0,4)$. Only the current individual's records enter the update.

At horizon eight an informed planner at 12 tickets favours skipping (3.26844% versus 2.73552%). At 16 it favours testing (4.32864% versus 3.61026% for skipping). Both present identical initial records. A single action distribution cannot attain both strict maxima. No extra inference time or storage can substitute for evidence missing **before** the first choice.

Across 64 starts at seven and eight rounds the four-weight controller beats using 14 fixed tickets on 58 of 128 equally weighted two-law comparisons and ties on the remainder. For the unmodelled intermediate rates the counts are below. At 14 the fixed-rate control knows the correct rate.

| Actual tickets | Four-weight model better | Equal | Worse |
|---:|---:|---:|---:|
| 13 | 2 | 70 | 56 |
| 14 | 0 | 70 | 58 |
| 15 | 12 | 70 | 46 |

These are [exact model comparisons](unknown.json). Giving a controller the right distribution over candidate laws is a substantive resource. The present planner does not discover its transition family or its objective.
