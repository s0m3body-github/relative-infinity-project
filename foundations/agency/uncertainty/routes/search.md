# Can an observer learn where a future reading comes from?

[Study](README.md) · [Exclusion plan](protocol.md) · [Identification plan](identify-plan.md) · [Physical contacts](switch.md)

At one opportunity a receiver chooses one of $m$ addresses and receives a binary comparison. Zero means the candidate bit agrees with the later display after correcting for the local switch. One means it is inverted. Keep the two signs distinct. The controller sees only these comparisons once the physical round trip finishes. No simulator label, outcome of an unqueried contact or future setting enters its update.

## Ruling out all nominated paths

One address might always give the same unknown sign with at most $e$ errors on that address. All other replies are unconstrained. Under the alternative each observed sign is conditionally fair given the entire permitted past and the port just selected. Ask how often an observer can exclude all paths by $T$ comparisons with no false exclusion under the path promise.

A port survives precisely while **at least one sign has occurred at most $e$ times**. A surviving sign choice and a list of anomalous trials give an explicit compatible explanation. Count both signs up to $e+1$ and move to the next address only when both counters reach that value. The [scanner](search.py) retains one address including an exhausted state and two counters. It uses at most $\lceil\log_2(m+1)\rceil+2\lceil\log_2(e+2)\rceil$ bits plus timing, local comparison, controls and record transport.

Let $L_e$ count fair draws until a single port is exhausted. An observer supplied only the comparison record can equivalently face independently preassigned fair streams per port. This follows by conditioning one step at a time even for queries selected by feedback. Every successful exclusion must consume at least the required prefix of **each** stream. The scan consumes exactly that much. No adaptive or randomized policy can improve its success at any deadline. The exact chance of a possibility surviving under the fair alternative is therefore

$$
P(S_m>T),\qquad S_m=L_{e,1}+\cdots+L_{e,m}.
$$

For $t\ge2e+2$ the final draw completes one of the two signs. Its previous occurrences occupy exactly $e$ of the earlier slots. Thus $P(L_e=t)=2^{1-t}{t-1\choose e}$. For $e=0$, a first sign followed by a geometric wait gives $P(S_m>T)=P(\mathrm{Bin}(T-m,1/2)<m)$ for $T\ge m$. Earlier exclusion is impossible. The mean is $3m$ contacts.

The exact [calculation](search_study.py) counts binary words. Set $a=2e+2$ and $A(z)=\sum_{j\ge0}2{a+j-1\choose e}z^j$. The numerator $P=(1-z)^{e+1}A$ has degree at most $e$ by finite differences. Coefficients of $A^m$ count minimal stopping words of length $am+j$. Differentiating gives a recurrence by comparing coefficients of $(1-z)P(A^m)'=m[(1-z)P'+(e+1)P]A^m$. Double the number already stopped per extra tick and add new stops. A separate optimization over remaining sign deficits and direct sign histories check these counts.

**Fixed schedules.** If the counts assigned in advance are $t_i$, the chance of finishing every port is $\prod_i P(L_e\le t_i)$. Consecutive positive probability masses have decreasing ratio $t/[2(t-e)]$. Their cumulative sums are log-concave too. To see this, divide each partial sum by its last mass. The resulting sum of backward products of inverse ratios increases, hence the ratio of successive partial sums decreases. Transferring one trial from a larger to a smaller allocation whenever they differ by two or more cannot hurt. Use balanced counts. Randomizing among fixed schedules cannot improve their maximum.

| Addresses | Feedback, no error | Fixed, no error | Feedback, one error | Fixed, one error |
|---:|---:|---:|---:|---:|
| 1 | 8 | 8 | 12 | 12 |
| 4 | 21 | 39 | 33 | 55 |
| 16 | 63 | 188 | 107 | 253 |
| 64 | 220 | 878 | 388 | 1,147 |

All are first deadlines with at most 1% survival under conditional fairness. With zero errors, feedback costs $\Theta(m)$ for fixed risk, while a fixed schedule costs $\Theta(m\log m)$ since each port retains a chance $2^{1-t_i}$ of agreement for $t_i\ge1$. The [full table](search.json) includes two, four and eight errors. Correlated constant and alternating streams have the same fair marginals under a random starting sign. One never contradicts itself and the other alternates immediately.

## Identifying the actual route

Change the promise. Exactly one uniformly chosen route always returns its fixed fair sign. Wrong ports give conditionally independent fair comparisons. The task is to report one address and sign, with a forced guess even on short records. Let $S_i$ now use zero errors and set $S_0=0$.

**Optimal joint success** after $T$ contacts is

$$
P_{\rm joint}=\frac1{2m}\sum_{i=0}^{m-1}
      [P(S_i\le T)+P(S_i<T)].
$$

A scanner that stays until a contradiction has reached route $i$ (zero-based) if $S_i\le T$ and learned its sign if $S_i<T$. Guess a sign on an untouched port. For worst-case guarantees over the hidden address and polarity, independently randomize the cyclic starting point and the fallback sign. Every fixed route then has the same success. The uniform prior upper bound on worst-case success is met. Charge the private starting label and sign. Correlation with the wiring can put the true route last every time. Results for that control are stored separately.

### Why abandoning a good lead early cannot help

Use the fair no-route law as a reference measure on transcripts. A particular signed hypothesis has likelihood ratio zero after contradiction and $2^k$ after $k$ matching queries. A live untouched port has two possible signs each of weight one. Thus maximize the expected **largest single weight** under the fair law, then divide by $2m$. Port choices may depend on the past. Their conditional probabilities are the same in the two laws and cancel.

Sort live ports in decreasing depths $k_i$ including zeros. Under the policy of always choosing a largest depth, an already sampled port dies after a geometric number of further fair comparisons. An untouched one takes one extra comparison. These lifetimes are independent. Let $D_i$ be the sum of lifetimes before port $i$. With $t$ remaining, the expected final maximum is the sum of

* $2^{k_i}P(D_i\le t)$ for each positive depth. Once reached, its weight doubles or dies with equal probabilities. Its expected contribution remains its initial weight.
* $P(D_i\le t)+P(D_i<t)$ for each untouched port. Its largest single weight increases from one to two at the first contact.

The first live port at the deadline is the maximum. These contributions therefore include ties and exhaustion. Prove optimality by induction on the horizon. At zero the formula is the maximum. Suppose the first move samples a later positive depth. Within ties choose its earliest representative. Even doubled it cannot outrank any preceding depth, and ties may stay in this order. Earlier contributions have one fewer slot. Its own contribution averaged over survival is $2^{k_i}P(D_i\le t-1)$. Later contributions are unchanged because the first trial just consumes the first draw of this port's lifetime. If the chosen port was untouched, take the earliest untouched one. It now ties or trails all previous live depths. Its contribution becomes $2P(D_i<t)$, also no larger. Later terms again see exactly the same total lifetimes. Querying an already dead port wastes a slot. The induction hypothesis on each successor completes the proof.

### Acting on a withheld display

The [receiver](identify.py) retains only the current address, progress and the first sign. It uses the new candidate bit to predict a new display before seeing the outcome. A wrong or untouched address gives a half chance of success under the independent balanced preparation. Thus, writing $A=m^{-1}\sum_iP(S_i\le T)$ and $B=m^{-1}\sum_iP(S_i<T)$, its address success is $A$, signed success $(A+B)/2$ and prediction success $(1+B)/2$. The optimality proof above targets **joint naming**. The other columns describe this same policy.

| Ports | Address at 99% | Joint at 99% | Withheld decision at 99% | Best fixed joint at 99% |
|---:|---:|---:|---:|---:|
| 2 | 7 | 8 | 7 | 8 |
| 4 | 14 | 15 | 14 | 26 |
| 8 | 27 | 28 | 26 | 66 |
| 16 | 52 | 53 | 51 | 155 |
| 32 | 101 | 101 | 98 | 350 |
| 64 | 197 | 198 | 193 | 773 |

For the fixed joint optimum order the planned depths largest first, then report the first viable port. At depth $k>0$ the expected maximum from that port alone is 2 and its death probability is $1-2^{1-k}$. Maximize $2+(1-2^{1-k})V(m-1,t-k)$ over the possible first allocations. Permitting any priority order includes the optimum because sorting is always feasible. Set $V(0,t)=0$ and $V(m,0)=1$ for positive $m$, then divide by $2m$. All [fixed and adaptive comparisons](identify.json) keep the same physical cost of one completed query. A guarantee on the time to name a real route assumes different background behaviour from the zero-error exclusion bound.
