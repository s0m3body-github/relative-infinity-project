# What can one life identify?

[Findings](README.md) · [Computational evidence](runs.md) · [Physical contacts](../receipts/math.md)

## The statistical experiment

Use the previous remote parity experiment with reliable fraction $p=1/2$. Draw $W$ once with $\Pr(W=1)=w$. Within each practice pair the forward contact type resets at $W=0$ and persists at $W=1$. Given $W$, different pairs have independent types, signs, return errors and station shocks. The return law is held fixed across environments. The station prepays two units from $(6,6)$. Its survival probability is $r=7/8$. The guaranteed-reply control has $r=1$.

The mark law conditional on a reply has mean $p^3$ or $p^2$, hence positive probabilities $9/16$ or $10/16$. In the mortal arm the weights of silence, negative and positive on denominator 128 are $(16,49,63)$ and $(16,42,70)$. Silence carries no likelihood ratio change. For $u$ positive and $v$ negative signs,

$$
L=(10/9)^u(6/7)^v.
$$

This still holds at a cut after a sequence of purchases chosen from local state. Given the same observed past, the probabilities of the installed action, the new reserve reading and mortality have no extra dependence on $W$. Their factors cancel. Include the program index when conditioning on a birth lottery. A dead receiver cannot act on a missing reply.

## The cost of drawing the world only once

Any accessible history has law $(1-w)P_0+wP_1$ for fixed conditional laws, even with adaptive interventions chosen without $w$. Thus its total variation distance at two prevalences is $|w-w'|\,\mathrm{TV}(P_0,P_1)$. Supplying $W$ itself dominates all these histories.

If $W$ is known, estimate $w$ by $1/4+W/2$. Expanding the mean squared error gives $1/16$ at every prevalence. For a lower bound put masses $1/4,1/2,1/4$ at $w=0,1/2,1$. Given $W$, the proposed estimate is the conditional mean and the variance is $1/16$. The average risk of any rule is at least this large. With unlimited independent practice conditional on $W$, thresholding the observed positive frequency midway between the two laws identifies $W$ with vanishing error uniformly over the mixture. This limit assumes continued access to records.

For finite $n$, let $x_i,y_i$ be integer bin masses in the two regimes with denominator $D=128^n$. The same prior and conditional variance decomposition give the stronger lower bound

$$
\frac1{16}+\frac1{8D}\sum_i\frac{x_i y_i}{x_i+y_i}.
$$

Indeed $W$ has marginal probability $1/2$ and posterior $y_i/(x_i+y_i)$. The two conditional means differ by $1/2$. Dropping less than $2^{-80}$ per bin gives the lower endpoint in the archive. The upper endpoint bounds this particular Bayes risk, without an assertion of finite-sample minimax equality.

For independent world draws per encounter, write $U$ for positives and $V$ for replies among $n$ offers. Then $(16U-9V)/(nr)$ is unbiased. A single numerator increment is $7,-9,0$ and its second moment is at most $63r$. Independence gives squared risk at most $63/(nr)$, also after clipping to $[0,1]$. Independent individuals can supply such draws. More measurements of the same $W$ cannot.

## The two-action decision

Take the $(6,2)$ branch of the [earlier 241200 preparation](../receipts/math.md). With no copy and one noisy pilot slot, keeping yields contrast $1/2$ in either world. Checking and then keeping on a mismatch and sending on a match yields $29/64,33/64$. Measure regret here in units of $1/64$ of contrast. A needless pilot costs three and a missed pilot costs one relative to knowing the task regime.

Let $a,b$ be probabilities of using the pilot after practice in the reset and persistent regimes, and $d=b-a$. Without a change, equalizing the two losses gives $3a+b=1$. A blind controller uses the pilot with probability $1/4$ and loses $3/4$. For an optimal informed rule take bins in decreasing likelihood order up to total cost $D$ at prices $3x_i+y_i$, splitting the final bin as necessary. At its likelihood $L_*$ the resulting rule minimizes average loss for prevalence $3/(3+L_*)$ by comparing $3(1-w)x_i$ with $w y_i$. Its two losses coincide, so this average also proves optimality against every prevalence.

Write $J$ for the probability that both practice and deployment have persistence. The two marginals remain $w$. Substitution of the four joint weights gives regret

$$
R=3a(1-w)+(1-b)w+4(w-J)d.
$$

If the task keeps the practice regime with probability $\lambda$ and otherwise redraws independently, $J=w^2+\lambda w(1-w)$. For the equalizer with $d\ge0$, maximizing over $w$ gives

$$
R_{\max}=3/4+(1/4-\lambda)d.
$$

This switch concerns a particular rule optimized for stability. An oracle that knows the deployment regime has zero regret.

## A guarantee for any nonnegative association

Require $R\le 3/4$ simultaneously for every prevalence and $J\ge w^2$. At independence the loss at $w=3/4$ is always $3/4$. The derivative there must vanish, giving $a+3b=1$. Substitution then gives

$$
R=3/4-4d\big[(w-3/4)^2+J-w^2\big].
$$

Thus $d\ge0$ is also necessary and together the conditions suffice. Increasing $d$ improves or preserves every allowed score. The best protected response selects bins in decreasing order of $(y_i-x_i)/(x_i+3y_i)$ up to cost $D$ with one randomized boundary. For any price $t$,

$$
d\le t + \frac1D\sum_i\max(0,y_i-x_i-t(x_i+3y_i)).
$$

The boundary price gives equality. Since $a\ge0$, $d\le1/3$. The limit is attained asymptotically by recognizing $W$ with vanishing error and randomizing in the persistent class to enforce the budget. At $w=3/4$, even $J=w^2-\epsilon$ for arbitrarily small positive feasible $\epsilon$ adds $4d\epsilon$ to the blind loss. No strictly responsive rule protects against both dependence signs in this two-action game.

### What the randomizer supplies

For $n\ge1$ slots and $k$ fair bits, pad early stops with unused draws. Under station mortality every word except all silence has both integer weights divisible by seven. If the controller pilots on $t$ tape values for the all-silent history, the equality requires

$$
4t\,16^n\equiv 2^k128^n\pmod 7,\qquad 0\le t\le2^k.
$$

Both bases are 2 modulo seven. Neither $k=0$ nor $k=1$ has a solution. Two bits suffice for a strictly responsive three-slot table, as witnessed in [the search](oddscoin.json). This obstruction assumes an exact guarantee and bounded input length. There is no independent timing noise or reserve randomness in this arm.

For one guaranteed reply, the counts of pilot tape values satisfy $25i_-+39i_+=16\,2^k$. For $k\ge2$ they equal $2^{k-2}-39j$ and $2^{k-2}+25j$. Positive response requires $j\ge1$, so $k\ge8$, attained by $(25,89)$. For $k=0,1$ neither right-hand side can be made from 25 and 39. In the multi-slot search a count-only program can select any number up to $2^k$ of tape values at each count. An ordered program can select that many for each permutation. The solver splits bins into two sets, enumerates attainable integer costs on each and pairs complementary costs, retaining the best response at each cost. Conditional order conveys no further information about $W$. It can replace an independent lottery.

## Charging the receiver

Start each reserve in $1,\ldots,8$. In every slot pay zero, one for recording routine probes, or three for recording plus both probes. A purchase requires strictly positive energy after payment. A fair direction gives six units to one reserve, saturating at eight. Subtract two from both, then independently drain two energy with probability $1/4$ and one maintenance with probability $3/4$. Either nonpositive reserve ends the history. The station is separate and receives no refund for failure. Skipping occupies the same time. With $n$ slots the two sign counts have at most $(n+1)(n+2)/2$ states, at most 15 or four bits on this grid, in addition to the slot clock, reserves and installed rule.

At deployment use the [one-round menu](../receipts/use.py) and a fresh $(8,8)$ backup. Keeping costs one, sending two plus one at the backup, copying both, dropping zero. An optional pilot costs one before choosing routes by sign. Keep a positive balance. For original and backup record survival probabilities $x,b$ conditional on the route, contrast is $x$ on a failed transfer and $x+(1-x)b$ on a good one. The original's bodily survival is separately recorded even if it sends. Pilot outcomes are generated from the physical type and error tickets. The final probability per birth is $1/2+t^2gC$ with $t=(9/1024)(7/8)^4$, $g$ the [earlier diagnostic excess](../preservation/math.md) and $C$ expected contrast including zero for deaths before action. The receiver has no access to the evaluator's hidden labels, ticket choices or physical history log.

Use raw contrast units for regret. An oracle skips practice, waits the same time and knows the task regime. It can maximize contrast at each terminal state. Extra expenditure cannot improve either oracle optimum because skipping can emulate a paid route with weakly greater reserves under identical pulses. For an achievable pair $(x,y)$ of contrasts minimize $\max(O_0-x,O_1-y)$ against oracle values $O_i$.

At each observed branch scale its set of continuation pairs by the two branch probabilities, coordinate by coordinate. Sum independent branch sets, take the union over available first actions, then take the upper convex frontier. Mixtures are allowed at birth since randomness for an entire finite tree can be drawn in advance. Recursion from the terminal menu is exact by conditioning on each accessible input. The optimum occurs at a vertex or where shortfalls tie on an edge. A scalar recursion at the supporting odds independently checks the optimum. The support is part of the design. Actual $w$ stays hidden.

The local replay compiles the two extreme optimal tables at that support, randomizes once, and propagates the actual reserve and receipt states forward. A separate count of purchases used for scoring is invisible to the program. A restricted two-slot calculation moves the second acquisition choice outside the sum over first marks, while still allowing different later uses of those marks. A second restriction enumerates all binary partitions of the three receipts, including constant output. Only reserves, installed program, clock and this bit survive the first cut.

## Protecting a paid controller

The following explains the common threshold in the finite archive. Write $B$ for the blind equalizer's contrast pair. Write $C_{ij}$ for the frozen trained policy's contrast when training sees regime $i$ and deployment sees $j$. For every strict gain $G$ both diagonal entries improve on the corresponding blind value by $G$. Set $D=C_{00}+C_{11}-C_{01}-C_{10}$. Averaging over the four possible regime pairs gives improvement

$$
G-D(w-J).
$$

Direct checks place both rows of $C$ on the same supporting line as $B$ at blind design prevalence $z\in\{1/4,3/4\}$. In other words, $(1-z)(C_{i0}-B_0)+z(C_{i1}-B_1)=0$ for both $i$. Solving for the off-diagonal entries gives $D=G/[z(1-z)]=16G/3$. Hence under retention the minimum improvement over all $w$ is $G(4\lambda-1)/3$. This is an identity conditional on the verified line and equalizers. A different physical action menu may change both.

For protection take the blind extreme on that line with first coordinate opposite the drift $(1-z)C_{00}+zC_{10}-B_0$ relative to $B_0$. Call the extreme pair $A$. Mix a fraction $\theta$ of the learned program with $1-\theta$ of this skipper. Solve the scalar equation $(1-z)U_{00}+zU_{10}=B_0$ for $U_{ij}=\theta C_{ij}+(1-\theta)A_j$. The line gives the same equality for column one. In all 235 cases the computed $\theta$ is strictly between zero and one.

The two line identities and two centering identities make the resulting improvement

$$
\theta D\big[(w-z)^2+J-w^2\big].
$$

For example, the matrix $U-B$ is $\theta D$ times the outer product of $(-z,1-z)$ with itself. This proves protection over the continuum of nonnegative associations. With any fixed positive lower bound on retention the minimum is strictly positive by compactness. Full retention gives minimum $\theta G/3$. At independent redraw $w=z$ gives equality. At the same $w$ switching to the smallest feasible $J=\max(0,2w-1)$ reverses the sign. This is a feasible construction within the original action and survival rules. Global optimality among protected paid controllers remains open.
