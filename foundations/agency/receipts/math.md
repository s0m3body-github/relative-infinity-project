# An untrusted receipt and a later decision

[Findings](README.md) · [Evidence and reproduction](runs.md) · [Resources](inventory.json)

## 1. What one echo conceals

A contact has a good type with probability $p$. That type transmits a sign accurately. A bad type replaces it by a fair sign, independently on each use. Keep the type between visits with probability $\lambda$ or draw again from the same prior. Draw all link processes independently conditional on the environment. Equivalently a link multiplies its input by two preassigned error signs with joint law

$$
P(X_0=x,X_1=y)=\frac{1+p(x+y)+cxy}{4},
\qquad c=c(\lambda)=p^2+p(1-p)\lambda.
$$

Indeed each sign has mean $p$, and the product contributes in expectation only when both types are good. These three moments determine all four probabilities. The advance tape and the type construction give the same conditional law for arbitrary input signs, including the second input chosen on the first reply. No controller receives the signs as labels.

Write $F_i$ for the forward error, $R_{ji}$ for return j and $C_{ji}=F_iR_{ji}$ for the observed product of the sent and echoed signs. An ordinary echo has means $p^2$ and product mean $c_Fc_j$. Exchanging the forward and return persistences preserves the whole pair law. Input adaptation only relabels this pair. Across independent episodes under a fixed setup, equality persists by conditioning on each preceding transcript. The claim concerns a compulsory echo. A remote processor that can originate its own messages changes the experiment.

### A fork and its failure

Two returns copy the same forward receipt. Keeping just $D_j=C_{j0}C_{j1}$ gives

$$
E D_1=c_Fc_1,\quad E D_2=c_Fc_2,\quad E(D_1D_2)=c_1c_2,\quad
c_F^2=\frac{E D_1\, E D_2}{E(D_1D_2)} .
$$

This is an ensemble identity. It needs independent paths and a nonzero denominator. The positive root and known $0<p<1$ identify forward persistence even when the two return persistences differ. At $p=0,1$ persistence is invisible. A shared error before the fork can be exchanged with a forward error, since multiplying sign pairs commutes. Neither two branches beyond that error nor duplicating one received bit resolves its location.

Let $a=c(l)<b=c(h)$. In the swapped pair the two parity means both equal $ab$, while their product mean changes between $a^2$ and $b^2$. The best success at equal odds is half the sum of the larger probabilities at every visible record. It is $1/2+(b^2-a^2)/4$ on parities, $1/2+p^2(b-a)/4$ when using different replies on the two visits, and $1/2+(b-a)/4$ on a direct forward record. The raw four-sign joint law can retain more information. Part of that evidence concerns the return lines themselves.

### What one remote bit buys

Hold the return law **fixed across the two forward alternatives**. The first forward input can be fixed positive by relabeling. At each visit a memoryless remote can only send a constant or multiply the received sign by a constant sign. If either visit ignores its input, no joint forward information survives. Otherwise both received replies, including an adaptive second forward command, are a reversible relabeling of ordinary echoes. The best success is $1/2+c_R(b-a)/4$.

A remote bit lets the station send the product of its two inputs on visit two. With fixed positive probes this gives success $1/2+p(b-a)/4$ for every allowed return persistence. For an upper bound give the final decoder $F_0$ and $R_0$. These convey no information about the alternative by themselves. Conditional on them, every first message and second input under deterministic rules is known. Every informative second message is a relabeling of $F_1R_1$. Conditional on $F_0=x$ the change in mean of $F_1$ is $x(b-a)/(1+xp)$. Conditional on $R_0=u$ the return mean $(p+uc_R)/(1+up)$ is nonnegative since $c_R\le p$. Averaging the absolute changes over $x,u$ gives $p(b-a)$. For a binary sign the equal-prior gain is a quarter of that. Free randomization cannot improve the bound, since one can condition on its seed. A single remote product attains it.

The restriction matters. With *swapped* nuisance persistence, sending constants both times exposes the return law itself. This already attains the direct benchmark and wins the finite program search. Perfect discrimination between these restricted explanations would still leave the physical source of a fault unresolved outside that pair.

## 2. Using the mark after a change

Let $W$ be the event of persistence, with supplied prior $w$. The alternative resets the type. The actual types and contact tickets in training and the later task are independent conditional on $W$. Their common reliable fraction is $p$. Given a reply, the one remote parity sign $z$ has conditional probabilities

$$
L_0(z)=(1+zp^3)/2,\qquad L_1(z)=(1+zp^2)/2.
$$

The future control table on branch $z$ is selected using masses $((1-w)L_0(z),wL_1(z))$. Silence selects the default. The stored record is just the received sign on a live return. The missing-return flag is available at that decision. No online observer receives $W$, a posterior label from the evaluator or unused tickets.

### One later pilot

The [earlier task](../preservation/math.md) asks which of two actuator laws produced the late report. That diagnosis is independent of $W$. The first sign is a reference for interpreting the second. Its carrier A can discard, keep for one unit, send for two or do both for three if equipped to copy. Sending also debits the new backup B one. Require strictly positive energy after the transaction. B starts at (8,8). Both bodies undergo $H$ passive pulse-six rounds. A live local record is exact. A backup can replace a lost original. If the deployment channel is bad its delivery is a fresh fair sign.

For a fixed route and expenditures, let $x$ be local record survival and $y=x+(1-x)b$ with $b$ remote record survival. An unassigned record has zero survival. These give contrast in the bad and good regimes of the **actual transfer**. Task credit is linear in contrast. Skipping the early pilot gives $x+p(y-x)$ in both environments.

An optional pilot costs A one before the change. A fresh return has mean $r=p$ or $r=1$ in the trusted control. For match sign $j$ its probability is $m_j=(1+jrp)/2$ in either environment. The joint mass of this sign and a good transfer is $pm_j$ under reset or $p(1+jr)/2$ under persistence. For the route assigned to sign $j$ use $m_jx$ plus this mass times $y-x$. Sum both signs. The pilot alone has no information about the environment. Experience changes how much the receiver should **trust** that pilot.

Every program (skip plus route or check plus two routes) thus has two contrasts $C_0,C_1$ and an original survival probability independent of $W$. For observed reserves $a$, set

$$
V_a(u,v)=\max_{\rm programs}(u C_0+v C_1).
$$

On a returned receipt use $\sum_z V_a((1-w)L_0(z),wL_1(z))$. Compare to $V_a(1-w,w)$ and to $V_a(1-w,0)+V_a(0,w)$. The last quantity is a ceiling for any training record independent of the later task given the regime. An unrelated receipt with its original marginal gives a mixture of the untrained programs and cannot improve the optimum.

## 3. Price, mortality and the whole prior interval

The original starts at $(e,m)$. Its training charge $d$ is zero for skipping, one when two probes are supplied, or three to initiate both probes and keep the result. If $e\le d$ the attempt fails. The remote station starts at $(6,6)$, prepays one unit for its cell and one for the reply, and survives the bridge with probability $r_s=7/8$. The original's independent [passive round](../lifetime/math.md) has a fair pulse direction $O$, energy shock $X=2$ with probability $1/4$ and maintenance shock $Y=1$ with probability $3/4$, zero otherwise.

$$
E'=\min(8,e-d+6(1-O))-2-X,\qquad
M'=\min(8,m+6O)-2-Y.
$$

Discard nonpositive pairs from the live mass $L_d(a)$. Preserve their contribution to the independent endpoint's fair fallback. Write $V_a=V_a(1-w,w)$ and $U_a$ for the value on a returned mark. Skipping and paying give

$$
B(w)=\sum_a L_0(a)V_a,\qquad
J_d(w)=\sum_a L_d(a)[V_a+r_s(U_a-V_a)].
$$

Erase the receipt by setting $r_s=0$ at the same expenditure. Replacing it by a sample with identical marginal is a separate frozen-controller intervention. For the upper bound supply the regime directly on every paid live branch, bypassing station failures. The same supply and shock tickets show that any extra charge only reduces the available energy. The better supplied controller can always imitate the depleted controller's feasible actions when comparing optimal values at ordered reserves. There is no unknown information about the task in the bridge shock. Thus an exclusion at price three holds for larger prices with the same future interface.

**All-priors certificate.** Each of the values is a sum of maxima of affine program scores. Between successive exposed intersections of the skipping programs, $B$ is affine. Subtracting it from the optimized paid value preserves convexity there. Hence the largest advantage occurs at a skipping corner or a prior endpoint. For a second computation use the full subdivision. Include the paid intersections and the prior preimages of their posterior intersections. If a posterior corner is $q$, its preimage on sign $z$ is

$$
w=\frac{qL_0(z)}{(1-q)L_1(z)+qL_0(z)}.
$$

Interpolate each affine piece and solve for the strict positive subintervals. The least successful-return probability sufficient for some strict gain has infimum given by the least ratio of the loss on erasure to the improvement from a guaranteed receipt. On an affine piece this ratio is monotone or constant where the denominator is positive. We retain the open boundary. [Exact calculations](receiptprice.json)

The task score per birth is $1/2+t^2gJ$ with $t=(9/1024)(7/8)^4$ and $g$ the exact excess of the [stored constant and timeout parity](../preservation/math.md). These eligibility gates and the final diagnostic world are independent of calibration. Survival means the original's own survival through the later task, even if it sent the record away. Survival is never added to this score.

## 4. Can one protect both outcomes?

For a fixed prior, every feasible route or pilot rule at one observable leaf contributes a pair (original survival, contrast) weighted by that leaf's probability. Total pairs add over independently programmable leaves. Take the upper convex boundary after every addition, retaining the most protective point of any horizontal tie. Also take the convex hull across the skip and paid preparations, since the decision to buy can use an independent lottery before any hidden outcomes. A fixed draw from this lottery selects a complete deterministic policy.

The best contrast at a survival floor is the maximum-contrast point if feasible and otherwise the interpolation at that floor. For each boundary segment with supporting price $b\ge0$, separately maximize contrast plus $b$ times survival by choosing the best local action at every leaf. This verifies the boundary against the full action menu. It also distinguishes a loss due to the bill from one forced by the later choice of action. [Survival checks](receiptfront.json)

### Between corners

Split at the active prior corners above. On an open piece the most protective maximizing skipper has constant survival $s$ and affine contrast $C(w)$. Its survival can jump at an endpoint tie. Using that endpoint's more favorable survival for the whole interval would change the question.

To exclude every improvement at survival at least $s$ it is enough to find a price $b(w)\ge0$ such that every allowed policy with pair $(S,J)$ satisfies

$$
J(w)+b(w)S(w)\le C(w)+b(w)s.
$$

At an endpoint the supporting range is found by intersecting these linear inequalities in $b$ at all frontier vertices. An affine price interpolating two permissible endpoint prices gives a quadratic difference for each fixed policy. For normalized interval coordinate $t$ the weights $(1-t)^2,2t(1-t),t^2$ are nonnegative and sum to one. Endpoint control bounds the first and last coefficients. Bound the middle coefficient by maximizing, over the **same action** at both endpoints, the average contrast plus half the cross sum of price and opposite survival. Add these maxima over leaves and compare with the baseline. This is a sufficient certificate. A single common price needs only endpoint checks because the difference is then affine.

For strict feasibility take an interior mixture, hold the plans and weights fixed and propagate each at both ends. Two linear inequalities give an open window on which it improves both outcomes. This proves existence without claiming the entire segment is profitable. [Interval certificates](receiptsides.json) · [Small lotteries and finite supporting prices](receiptmix.json)

## 5. A small witness with the entire action table

Use initial (2,4), $H=1$, $p=1/2$, no copy and an untrusted future pilot. The only possible original survivors of the bridge got an energy pulse. Their remaining maintenance is one or two. Energy is six or four on skipping and five or three on paying one. The lower reading has mass $1/8$ and the higher $3/8$ per birth. Both paid and unpaid early survival equal $1/2$.

For the best skipper in the prior range $[27/37,7/9]$, the contrast is

$$
B(w)=1/4+(3/128)\max(0,w-3/4).
$$

At high energy one can keep without checking or check, keep after a mismatch and send after a match. At low energy send. The former high-energy choice allows survival $3/16$ across all starts. The latter gives $9/64$. At the tie the more protective alternative is available. These are also the protected survival floors on the corresponding open pieces.

For a concrete alternative, on one third of starts buy the register. If bought, send unless the reserve reads five **and** the receipt is positive. Only then check, keep on a mismatch and send on a match. On all other starts skip, keep at six and send at four. The lottery and the receipt come before the final unknown reference. Conditional on physical inputs every branch has an assigned action. The one-third draw is a separate resource. Three fair bits can implement the other verified purchase probability $3/8$.

For each fixed rule, the two axis values are affine in $w$. [The endpoint evaluations](receiptmix.json) give the one-third program's contrast as $65557/262144$ at $3/4$ and $9223/36864$ at $7/9$. Its survival is respectively $40961/262144$ and $3839/24576$. Intersecting both strict improvements on the right gives $3/4<w<963/1277$. On the left survival falls below the floor. Outside the paid advantage interval even the best paid policy cannot strictly improve diagnosis, and random mixtures with skipping cannot repair that. At $w=217/288$ a fair half fails by $11/4194304$ in survival. Replacing the returned sign by a fresh sign with its correct marginal changes the one-third contrast advantage to $-90929/1358954496$. This separates use of experience from randomization alone.
