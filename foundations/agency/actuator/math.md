# Locating a fault and buying evidence

[Question](README.md) · [Evidence](runs.md) · [Earlier contacts](../probes/math.md)

## Which observer?

The physical boundary is just after a sign actuator $A$. Its input is a locally issued $u=\pm1$, its output $Au$. An external path multiplies by $B$. The experimenter can specify the hidden signs for controls. The receiver can use only its local state, issued commands, clock and physical replies. It updates counters on receipt and can issue a subsequent pulse. An unsuccessful read exposes silence. Independent mortality terminates the receiver's history.

The [old remote station](../probes/station.py) sees the unchanged first pulse and $BAu$ through the old two-visit contact. In regime 0 both types are sampled independently. In regime 1 the type persists within that exercise. A type is equally likely to copy or to replace with a fair sign. For the station that recognizes two negative arrivals, the probabilities before return noise are

| Input to contacts | Reset | Persistent |
|---|---:|---:|
| $+,+$ | 1/16 | 1/8 |
| Opposite signs | 3/16 | 1/8 |
| $-,-$ | 9/16 | 5/8 |

The old returned positive probability conditional on station survival is $(1-b)/2+bP$. A fixed positive first command loses the ability to see $AB$ in the persistent regime. With both first commands and $b>0$, all four regime and product combinations have distinct laws. This means distinguishable distributions. One draw need not identify the combination.

For arbitrary remote gates and policies couple the histories in worlds $(A,B)$ and $(-A,-B)$ using identical private tickets, supplies and controller states. Every contact input is identical, hence so are all later remote records, survival events, stops and commands by induction. A downstream pickup of unknown sign $C$ reports $CA$ after multiplying by the remembered command. Reversing $C$ as well preserves this record. The strong equivalence is for this class of interactions. It ends under either intervention below.

* Send the command around the actuator twice. Now the remote contact receives $Bu$. Comparing the two remote laws can separate $A$ and $B$.
* Use the same pickup before and after the actuator. Its normalized signs are $C E_1$ and $CA E_2$, with independent errors of mean $c$. Their product has conditional mean $Ac^2$. The fair prior gives accuracy $(1+c^2)/2$ on two live replies. With each reply present independently with probability $r$ the total is $(1+r^2c^2)/2$. If either is missing the other reports a fair nuisance sign. With fresh independent $C$ on every visit even a full history is uninformative. A trusted pickup at the output gives $(1+rc)/2$ with one reading.

This experiment assumes no additional change of the orientation caused by the pickup itself. The charge, wait and exposure to mortality are explicit. Dynamics of a switching or nondestructive sensor would be further assumptions.

## A single policy for many future uses

Fix $R_0=1$, choose $R_1,\ldots,R_K$ independently and fairly, and set $S_i=R_{i-1}R_i$. This is an invertible change of variables, so the $S_i$ are independent fair signs. The goal concerns $A=R_K=\prod_i S_i$. For $K=2$ these measurements are precisely $C,CA$. The terminal payoff may be any finite table on actions and $A$. The controller can receive the table after sampling. An externally specified table carries no hidden information about the individual history.

Each slot reads one edge. The independent return probability is $r$, and a returned sign is correct with probability $p=(1+c)/2$. Write $q=1-p$. For now $0<c<1$ and $0<r\le1$. The controller records signed vote differences $x_i$ and sets $d_i=|x_i|$. Conditional on a transcript the likelihood factors by edge. Action selection based on past replies adds no hidden likelihood factor. Thus

$$
m_i=E[S_i\mid\text{record}]=\tanh(x_i\ell/2),\qquad
\ell=\ln(p/q),\qquad m=E[A\mid\text{record}]=\prod_i m_i .
$$

Symmetric sign accuracy is $(1+|m|)/2$. For predetermined counts $n_i$ of successful readings, averaging gives $(1+\prod_i V_{n_i})/2$, where $V_n$ is the total variation between the two binomial count laws at $p$ and $q$. Indeed the uniform prior predictive mass cancels the denominator of $|m_i|$ in that average. The product formula also applies conditional on a sign-blind schedule of successful counts. Do not apply it to counts chosen using reply signs.

**Finite decision theorem.** When every edge has the same cost, latency, return and noise law, with a fixed number of opportunities and no coupling to the next physical state through the choice of edge, it is optimal at every step to sample any edge of smallest $d_i$. This holds simultaneously for every terminal decision about $A$ above.

**One reading.** Given the record, acting optimally on the terminal table has value $V_0(x)=g(m)$ for a convex $g$, the maximum of the affine conditional payoffs of each action. Let $T_i$ be the conditional expectation operator for one further reading of edge $i$. Without erasure the possible new $m_i$ are $(m_i\pm c)/(1\pm c m_i)$ with probabilities $(1\pm c m_i)/2$. Updating different edges commutes. If $|m_i|\le |m_j|$, the distribution of the new product obtained by reading $i$ spreads at least as far in **both** directions from its mean as reading $j$. For nonzero $m$, reflect the axis if needed to make $m$ positive. For $t=|m_i|$ the upward and downward distances are

$$
|m|c\frac{1-t^2}{t(1+ct)},\qquad
|m|c\frac{1-t^2}{t(1-ct)}.
$$

Both decrease with $t$. For the second, the derivative has numerator $-1+2ct-t^2\le0$ after removing positive factors. If $m=0$ only reading a unique zero can move it. Both experiments have the same mean. The chord of a convex function across the larger interval bounds its values on the smaller one. Mixing each with the same erasure at the mean preserves the order. Consequently $(T_i-T_j)V_0\ge0$ whenever $d_i\le d_j$.

**Induction.** Put $V_{h+1}=\max_i T_i V_h$. Claim $(T_i-T_j)V_h\ge0$ for every ordered pair $d_i\le d_j$. Ties give equality by exchanging the two coordinates and, for opposite signs, reversing both. Those symmetries preserve the product and the update law at every depth. Suppose $d_i<d_j$ and the claim holds at depth $h$.

* If $i$ is minimal it remains a minimum after every possible $j$ update, since a margin changes by at most one. Hence $T_j V_{h+1}=T_jT_i V_h$ and $T_i V_{h+1}\ge T_iT_i V_h$. Their difference is at least $T_i(T_i-T_j)V_h\ge0$, using commutation and the ordering after any $i$ update.
* Otherwise some minimal $k$ has $d_k<d_i$. It stays minimal after either update. The difference equals $T_k(T_i-T_j)V_h\ge0$.

This proves the claim at all finite depths. The endpoints $c=0,1$ follow for finite policies by continuity, or directly by ignorance and noiseless resolution of the unread edges. Exogenous reserve paths independent of location can be conditioned on before applying the same proof when every slot is externally funded. A policy that can decline a charged measurement on the basis of its signs needs the separate cost calculation below.

**What can arrive late?** For any new prior on $A$ that leaves the conditional distribution of the other frames given $A$ unchanged, reweight the two payoff columns by twice the new prior. The uniform-prior expectation is then the requested expectation for every policy. A fixed finite decision with an additional cue drawn only from $A$ at the end can likewise be expressed as a choice of contingent actions. This gives a decision comparison in the sense of [Blackwell](https://www.degruyterbrill.com/document/doi/10.1525/9780520411586-009/html). Store the endpoint likelihood if practice is over. While collecting, the full margin state supplies the next action. Replacing the goal with one internal sign breaks the conclusion. With two live slots, one reading on each of two edges maximizes endpoint accuracy, while an experiment that cares only about a specified edge can ignore its neighbour. With three live slots, the latter can strictly improve by using all three there. Unequal edge reliabilities also invalidate the equal-step argument.

The proof for arbitrary payoffs extends the registered symmetric decision claim. The [late computation](late.py) checks convex functions $(m-z)_+$ at every reachable posterior breakpoint $z$ in a finite grid. On the finite set of possible posterior means any convex payoff is affine plus a nonnegative sum of those hinges by differencing its slopes. An affine payoff has equal expectation under all policies. Thus these checks also cover asymmetric losses.

## How many comparisons?

This is a noisy parity problem. [Feige, Raghavan, Peleg and Upfal](https://epubs.siam.org/doi/10.1137/S0097539791195877) give established noisy decision-tree bounds. The derivations below address the prior, erasures and three acquisition interfaces here. We have not established mathematical priority.

For fixed $0<c<1$ and $0<r\le1$, let $n$ be the total number of slots. For each row the best symmetric sign success tends to chance below $(1-\epsilon)LK\ln K$ and to one above $(1+\epsilon)LK\ln K$ for any fixed $0<\epsilon<1$ as $K$ grows. Use natural logarithms and $I_r=-\ln(1-r+2r\sqrt{pq})$.

| Information allowed while choosing measurements | $L$ |
|---|---:|
| No replies | $1/I_r$ |
| Presence or absence only | $1/(rI_1)$ |
| Full replies | $1/(rc\ell)$ |

**Fixed schedule.** For $s$ slots on one edge let $P,Q$ be its two one-slot laws including erasure. The error under a fair prior is half the sum of the pointwise minimum of the two product likelihoods. Normalize their one-slot geometric mean by its total $e^{-I_r}$. This tilted law has zero sign drift. Under its product law the error is

$$
\tfrac12 e^{-sI_r}\,\mathbb E_{\rm tilt}\exp(-\ell |X_s|/2)
$$

with $X_s$ the signed count. The expectation lies between a constant times $\exp(-O(\sqrt s))$ and one, by the variance bound $\mathrm{Var}(X_s)\le s$. The single-edge bias equals one minus twice this error. Equal allocation above the stated scale makes the sum of errors vanish. Below it a positive fraction of edges must have at most $(1-\epsilon/2)\ln K/I_r$ readings, so the sum of their errors diverges and the product bias tends to zero. Randomizing a fixed schedule cannot improve its maximum. For **availability alone**, condition on the complete presence sequence. Use $r=1$ for successful counts and concentration of the total near $rn$ at this scale. Rotating through the edges on successes realizes a balanced allocation online.

**Full feedback, lower bound.** Preassign each edge an independent infinite tape of truth-aligned increments $+1,-1,0$ of probabilities $rp,rq,1-r$. Let $Y_i$ be the sum used on that edge. Even under adaptive selection the sequence of newly used aligned increments is independent with drift $rc$. For each tape let $D_i$ be its greatest excursion below zero over all time. The nonnegative martingale $(q/p)^{Y}$ on a single tape, stopped at the first descent to $-d$ or a finite cut, gives $\Pr(D_i\ge d)\le(q/p)^d$. Thus $\sum_i D_i=o(K\ln K)$ in probability by the finite mean and Markov's inequality. Since

$$
\sum_i |x_i|=\sum_i |Y_i|\le\sum_i Y_i+2\sum_i D_i,
$$

concentration below the proposed scale puts the mean absolute margin below $(1-\epsilon/2)\ln K/\ell$ with probability tending to one. Using $1-\tanh(t/2)\ge e^{-t}$ for $t\ge0$ and convexity,

$$
|m|\le\exp\left(-\sum_i e^{-\ell |x_i|}\right)
\le \exp\left(-K\exp(-\ell\sum_i|x_i|/K)\right)\longrightarrow0 .
$$

This bound is uniform over policies. Any early stop can be padded by additional readings that the controller ignores.

**Full feedback, upper bound.** Read each edge until its absolute margin first hits $h=\lceil(1+\epsilon/2)\ln K/\ell\rceil$, then move on. Before all edges finish, the sum of used aligned increments is strictly below $Kh$. Extend the sequence by independent increments after completion. Above the proposed scale, failure therefore has vanishing probability by concentration. On completion the posterior bias is $\tanh(\ell h/2)^K\to1$. The threshold rule suffices for the leading cost. It need not be the best finite policy.

## Finite certificates at 90 percent

At $r=1$, $V_{2d}=V_{2d-1}$ for $d\ge1$ by fair tie breaking. One more reply only improves expected correctness at a tie, giving

$$
V_{2d+1}-V_{2d-1}=c\binom{2d}{d}(pq)^d,\quad V_1=c .
$$

The increments decrease. For a nonzero product each edge must receive a reading. Thereafter spread extra pairs as evenly as possible because each next proportional gain decreases. An unpaired leftover cannot improve the product. This yields the exact fixed optimum.

For the threshold policy above, when $nc>Kh$ the probability of finishing is at least $(nc-Kh)^2/((nc-Kh)^2+n(1-c^2))$ by the one-sided variance bound. Multiply by $\tanh(\ell h/2)^K$ for a guaranteed bias with a fair guess upon timeout. The [first refinement](passage.py) replaces that conservative bound with an exact time calculation.

For a truth-aligned single walk, weight its two exits by $+1,-1$. The generating function of the signed exit time from zero is

$$
F_h(z)=\frac{(p^h-q^h)z^h}{D_h(pqz^2)},\qquad
D_0=2,\quad D_1=1,\quad D_h(t)=D_{h-1}(t)-tD_{h-2}(t).
$$

Indeed the interior equation is $f_i=z(p f_{i+1}+q f_{i-1})$ with $f_{\pm h}=\pm1$. Its two geometric solutions have ratios $\alpha/(pz),\beta/(pz)$ where $\alpha,\beta$ solve $y^2-y+pqz^2=0$. Solving the two endpoint equations gives $f_0=F_h$ since $\alpha^h+\beta^h=D_h$. The parity bias through slot $n$ is the cumulative coefficient sum of $F_h^K$ through degree $n$ by independent exits. The code counts integer weights with denominator $16^n$ and expands the inverse power using $D (D^{-K})'=-K D' D^{-K}$. It tries every integer threshold capable of improving the current time, with $Kh$ as a hard lower bound. For shorter schedules [direct propagation](front.py) follows the optimal least-margin rule to its first crossing.

## What changes with a cost?

The two-edge receiver starts with reserves $(e,m)$ in $1,\ldots,8$. In every slot pay the selected debit first while keeping energy positive. A fair pulse adds six to one reserve, capped at eight. Subtract two from both, then an extra two from energy with probability $1/4$ and one from maintenance with probability $3/4$, independently. Survival requires both strictly positive. Denote the unconditioned surviving transition masses by $P_f(z,z')$ at fee $f$ and their sum by $s_f(z)$. Each attempted pickup also spends two at a fresh (6,6) station, so $r=s_2(6,6)=7/8$. The receiver waits the same round even on a skip.

At the terminal request the receiver multiplies the desired sign by its more likely actuator sign. A single pass yields $s_1(z)(1+|m_A|)/2$ where $m_A$ denotes the posterior mean of $A$. If available, repeating the traversal yields $s_2(z)$. It enters the maximum **at the observed reserves**. For remaining slots, maximize the expected next value over waiting or either affordable pickup. Sum the product of the reserve transition mass and the local reply law. A dead branch contributes zero. The [main recursion](budget.py) uses absolute margins with exact likelihood factors. The [second recursion](power.py) carries all four signed hypothesis weights.

For the comparator without signs during practice, the state carries successful counts and reserves. Integrate over sign margins only at the terminal decision, taking the best terminal action separately for every observed record. A completely ignorant skipper can still select the terminal route on the basis of actual reserves. Giving that choice in advance only understates the comparator.

With external power every extra observation can be ignored without changing the receiver's transition. With one terminal pass this factors success into delivery survival under passive waiting times the best free sign accuracy. With an optional second pass the terminal maximum is a convex function of the signed posterior. This changes which observations have value.

At four slots three live returns can be arranged as one on the input and two on the output. A missed reply leaves at most three returns, where balancing successful counts attains the best value. To see the three-return case, a positive product needs both edges. After one reading on each, their magnitudes are equal. Two first readings on one edge leave the other mandatory for any improvement over ignorance. For the four-return comparison the first two can likewise be placed on opposite sides by the theorem. A sign-blind schedule can realize either final split 2+2 or 1+3 from the same three-return prefix. At the fourth choice, the output confidence is zero or $2c/(1+c^2)$ with probabilities $(1-c^2)/2,(1+c^2)/2$, while the input confidence is $c$. For each surviving reserve state, [fourth.py](fourth.py) takes the difference between averaging the two branch maxima and maximizing the two averaged scores. Include fourth-slot erasure, both remaining supply rounds and the probability $r^3$ of three preceding replies. This reconstructs the complete gap independently of the two Bellman optimizations.
