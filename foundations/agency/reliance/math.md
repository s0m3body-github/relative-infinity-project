# What did the receiver learn by surviving?

[Findings](README.md) · [Replications and failures](runs.md) · [Preparation](protocol.md) · [Dependencies](inventory.json)

## One trial of the apparatus

Keep the [original birth event](../retention/math.md#two-local-histories). Both first pulses reached energy and suffered the large drain. The donor saw no movement. These events jointly have probability $9/1024$. The answer A is the donor's report. Given a donor miss it matches the donor's setting with probability $8/9$. The task depends on that setting with probability $7/8$ and otherwise on a fair bit. Thus a surviving answer scores with probability $(8\cdot15+1)/144=121/144$. The receiver has erased its original local evidence and has independent initial polarity. The answer remains fixed, with no correct-answer feedback. Subsequent masks, sign, reserve shocks and gate draws are independent of correctness. Multiply the live fraction in this study by **both** factors for correct deliveries per birth.

One controller continues for H rounds or until death. A prepared station supplies energy four, maintenance five or six, an old switch matching its starting polarity, one pulse of six, and the original local reserves and actuator. A surviving receiver moves on to the next prepared station and discards both reserves. A perfect clock, these replacements, reset and retention are supplied. A separate stock B pays for transmissions. Idling costs zero fuel. One reliable edge out and one back cost two, or three with the extra status line. Each launch costs one local energy regardless of the reply. The original passive live probability is $b=7/8$ at both energies four and three. The ordered events in [the earlier comparison](../retrieval/math.md) and [the reserve law](../lifetime/forward.py) fix these probabilities.

The two physical couplers have orientations $S$ and $S\oplus D$. They act before the gate. Each changes the actuator and the outgoing challenge with the same fresh fair mask. The mask cancels against the new actuator in the guess. S cancels across passes. For challenge R and resulting local polarity K, the return is $Y=G(R\oplus K\oplus D)$ with independently open gate G of probability $7/8$. The guess $R\oplus Y$ is exact up to D when open. D toggles independently with probability w between rounds. R, Y and the gate alone have identical distributions for both signs.

A rule can wait or diagnose and command on both diagnostic outcomes using this guess or its complement. Apply the original terminal program to its report and movement J. With the correct guessed polarity the live masses at $J=0,1$ are $(8,7)/16$. With the wrong polarity they are $(1,0)/16$. The three programs give the old single-round upper envelope. **Repeated optimality is restricted to this menu.** A dominated one-round program could be a useful sensor under another contract.

In units of 1/16, the masses for (right guess, wrong guess) at $D=0$ are $(8,1),(7,0)$ for binary $Y=0,1$, and $(1,1),(14,0)$ for closed and open flagged replies. Swap each pair on reversal. For a chosen pair $(u,v)$, joint live counts out of 256 are $(8u+v,7u)$ when steering, $(14(u+v),0)$ for passive receipt. [Direct propagation](channel.py) tests both signs, starting polarities and maintenance levels through the original switch and actuator. No simulated receiver reads D.

## The selection control

Only time, remaining fuel, prior gate or binary cells, attempted rules, continued operation and explicitly retained movements survive a round. A movement used in a command is then either retained or erased along with any other copy, including the diagnostic report and command that could reconstruct it. Terminal reserves and the hidden setting are inaccessible. The control with J erased can use the entire remaining history. A population can improve through selection even with a fixed rule.

Suppose the first flagged trip is required. Steer positive when open, otherwise wait. From a fair start, conditioning on an open attempt and survival gives $P(D=0)=15/16$. Conditioning also on J gives 1 after movement and $8/9$ otherwise. On the next open gate the positive rule is worth using for belief $p=P(D=0)$ exactly when $(1+14p)/16>b$, or $p>13/14$. Drift replaces p by $w+(1-2w)p$. The movement branch crosses at $w=1/14$ and the pooled branch at $1/98$. Any $1/14\le w\le1/2$ prevents all future strict gains from a fair start, by conditioning on each round and bounding its live probability by b.

A replay samples the memory input from its distribution in the intact population conditional on the live branch, independently of D. It leaves physical commands already made intact. On the first attempt a single bit recording an open live movement attains the full two-round value with perfect writes. The matched replay restores the erased optimum after reoptimization. The frozen controller can do worse.

## Solving the finite rack

A plan has two integer live counts, one per current D. For $w=n/d$ the common denominator with h rounds left is $(256d)^h$. Start from $(1,1)$. For a route costing c use the continuation frontier at $(h-1,B-c)$. For live counts $l,r$ of a local outcome, transform each continuation $(x,y)$ to

$$
\big(l((d-n)x+ny),\ r(nx+(d-n)y)\big).
$$

If J is erased, sum its counts **before** choosing the continuation. Otherwise add independently chosen vectors for its two possible values. Take the union over actions, then the sum over observed reply cells, then the union over affordable routes. Retain the upper convex frontier at each step. For any prior the score is a linear functional with nonnegative coefficients. It maximizes separately on each observable branch. This proves that pruning cannot improve or reduce the optimum, including against arbitrary private randomization. [Integer solver](plans.py) · [Direct physical belief recursion for short racks](audit.py)

With $B=3H$ a flag can simulate a binary port. On an open gate the payload value is fair independent of D, and after the guess has been formed the live kernel depends only on agreement. A closed gate means a zero payload. A passive outcome after paying has the same live probability and posterior as skipping. Therefore one may skip, or wait on closed and optimize on open. Steering on closed has live probability 1/2 and gives no sign evidence. A clocked table can implement this policy by emitting only the chosen action and the next cells for closed, live miss and live hit. [Compilation and independent forward evaluation](machine.py)

## Paying for information with a biased start

Let $1/2\le p\le13/14$, $0\le w\le1/2$, $f=1-14w$. Two passive rounds give $b^2$. Waiting first leaves no profitable last trip. On the first open gate the opposite convention survives with probability at most 1/2. For the positive rule the joint masses for D equal to zero and one are $(7p,0)/16$ on a live movement and $(8p,1-p)/16$ on a live miss. The last positive action earns an increment proportional to $fx-(12+f)y$ on a live row $(x,y)$. This follows by applying drift and subtracting b on the open branch. Both rows favour the original sign weakly, so the opposite rule cannot improve the last score.

Write $L=7pf$, $U=8pf-(1-p)(12+f)$ and $[x]_+=\max(x,0)$. The exact improvements over waiting are

$$
\frac{49}{16384}
\left[16(14p-13)+
\begin{cases}
[L]_++[U]_+ & \text{with movement},\\
[L+U]_+ & \text{after erasure}
\end{cases}\right]_+ .
$$

For $f>0$ the two roots for strict benefit are the smaller of $208/(224+7f)$ and $(220+f)/(236+16f)$ with J, and the smaller of $13/14$ and $(220+f)/(236+16f)$ without J. The latter uses the option to win immediately just above $13/14$. For $f\le0$ both cuts are $13/14$. Hence a strict separation exists precisely when $f>0$ and $7f^2-1564f+192>0$. At $w=7/100$ the interval is $(10400/11207,13/14]$. At the upper endpoint the first steering decision is immediately indifferent. At the interior midpoint it has an immediate cost. [Installed one-bit rule and sign swap](edge.py)

## Why three persistent states suffice at a static fair start

Assume full stock and $w=0$. Use states fresh, one live miss, and confirmed. Confirmation means a hit or at least two live attempts. A fixed positive sign convention is enough by symmetry. Let $a=119/128$ and $c=21/128$ be unconditional one-round survival for always steering positive on open when correct and wrong respectively.

After confirmation the odds favouring positive are at least 64. Every subsequent live positive attempt increases the odds or gives certainty. For any $p\ge13/14$, always steering on open is optimal by induction. Waiting on open keeps p. Positive steering beats that choice since its two sign contributions relative to waiting have multipliers $1/16$ and $-13/16$, and the better sign also has the larger future live probability. Negative steering cannot beat even the positive contribution alone, since the future under any sign is bounded by the informed $a^{h-1}$. Erasing J puts a survivor immediately in this regime at odds 15.

At odds 8 after a single miss, wait if only one round remains. Otherwise the value of positive steering on the current open gate, with r rounds including this one, is

$$
A_r=\frac{120a^{r-1}+c^{r-1}}{144}.
$$

Any live result now confirms. At $r=2$, $A_2>b^2$. For $r\ge2$, $A_{r+1}>bA_r$ since $120(a-b)a^{r-1}>(b-c)c^{r-1}$. Thus waiting for another open gate cannot help. This follows by induction since a closed gate has the same continuation as waiting and the optimal unconditional value at r is at most $A_r$. Negative steering again loses by the informed bound.

At a fresh open gate the value after erasure is $(15a^{r-1}+c^{r-1})/32$. For $r\ge2$ add $(9/32)(7/64)^{r-2}(35/1152)$ with J. The only difference is a first live miss followed by closed live gates until the last round, when acting at odds 8 would lose $35/1152$ relative to waiting. At $r=1$ the attempt survives with probability 1/2. Both expressions are below $b^r$ through 11 and above it at 12 by direct substitution. For $r\ge12$ both grow relative to $b^r$. In the one-step difference after subtracting b times the previous value, the positive term $15(a-b)a^{r-1}/32$ dominates both negative terms already at 12, and their ratios to it decrease. The same induction proves that a fresh controller attempts on open exactly when at least 12 rounds remain.

Thus for $H\ge12$ there are $H-11$ possible first attempts that contribute to the difference. Each needs a live closed gate at every other earlier or intervening position. The exact additional survival probability from retaining J is

$$
V_J-V_{\rm erased}=(H-11)\frac{245}{32768}\left(\frac7{64}\right)^{H-2}.
$$

The difference is zero for shorter racks. The clock and initial sign convention are supplied. Three states suffice and we make no minimality claim. This formula explains why an observed improvement among long-lived controllers can greatly overstate the contribution of the retained movements.

## A fair start with drift

The optimized result is nonincreasing in w on $[0,1/2]$. To emulate a larger rate v, privately toggle a convention bit at rate $(v-w)/(1-2w)$ and invert the chosen steering sense when that bit is set. The effective sign has rate v. The live and J laws are unchanged under the simultaneous relabelling. The controller can ignore its extra private tape except for relabelling. Some deterministic plan does at least as well. This justifies exact bisection. The value is continuous because the finite plans have polynomial probabilities. The upper endpoint can already be on the passive plateau.

[Station interventions](gate.py) change when J may be retained and solve the whole problem again. These comparisons concern the controller's permitted data. Driving an already compiled circuit with a replacement bit tests a separate causal question. Replay probabilities are calibrated from the intact population at each clock position and incoming cell among live open attempts. After the first replacement the population may change. The same calibrated table stays installed. Each step rounds each resulting mass down to a multiple of $2^{-192}$ and adds one such unit per cell and sign to an error allowance. A substochastic transition cannot increase missing total mass. The lower sum and that sum plus the allowance enclose the result. The ordinary forward pass, thresholds and optimal reprogramming use exact fractions.

A preloaded tape of independent tickets gives the same live and movement rows at either sign. [The tape](edge.py) uses a four-bit gate and error ticket and a four-bit switch and diagnostic ticket per flagged contact on the projected alphabet. Include initial sign and drift tickets separately. The same row kernels imply the same visible histories inductively for these interventions. This leaves fresh randomness and hidden preselection indistinguishable in this model.

## Which dates can matter?

Let C be a fixed set of dates where the receiver may carry J into its future. It still has all the other records. Define a win by strict improvement over the completely passive strategy after reoptimizing over the entire permitted menu. A controller can ignore a newly permitted measurement. Hence a winning C makes every superset win and a losing C makes every subset lose. In particular a winning singleton and a losing complement at the same date decide every calendar. This proves a condition for **strict benefit**. Reproducing the full optimal value can take more.

[The calendar solver](calendar.py) splits an undecided interval of sets by requiring or excluding one more date. It stops at a winning lower endpoint or a losing upper endpoint. The intervals are disjoint, cover all subsets and their sizes are powers of two. Removing nonminimal winning and nonmaximal losing endpoints leaves a certificate of the decision on every subset. Earlier rounded damage estimates choose only the split order. The decisions compare integer ratios.

For a second computation start with the constant continuation vector (1,1). With full fuel, eliminate the binary option as above. Write (c,b) for a continuation vector after a closed gate and (x,y) after an open live miss, both already mixed by drift. Let z be the largest first coordinate over those mixed continuations. A live open hit identifies the current sign. Thus positive steering gives the following vectors at each stage, in the same integer units as before.

* With a write, use $(28c+112x+98z,28b+14y)$.
* Without a write, use $(28c+210x,28b+14y)$.

Include their reflections and the idle vectors $(224c,224b)$. Enumerate the Cartesian products and intersect the resulting affine functions of prior odds. This route uses neither the primary solver's hull merger nor its code for the physical rows. It shares the assumed physics. Agreement at the decisive endpoints checks the entire classification by the same inclusion argument.
