# Which fault, and how much of the evidence must survive?

[Main results](README.md) · [Calculation record](runs.md) · [Physical inputs](../calibration/math.md)

## Observable histories

The original qualifying event has probability $e=9/1024$ per birth. The answer locked by the donor is correct with probability $c=121/144$. During calibration the receiver survives each station independently with probability $b=7/8$. The four outcomes of a **separate** test actuator are closed gate C, live miss M, live movement J and timeout D on an open test. D refers to the test load. The receiver can still act afterwards. A clocked sensor observes only the returned record.

Given the applied polarity $s=\pm1$ and positive command, write the conditional probability of symbol i as $m_i+s v_i$. A reversed command negates v. The earlier actuator gives

$$
256m=(32,63,49,112),\qquad 256v=(0,49,49,-98).
$$

The [contact reconstruction](../calibration/forward.py) and preset ticket control give the same numbers. A merged sensor sums both rows over each cell. The muted sensor still distinguishes gate closure. No decision accesses the underlying sign, prior draw, discarded material or cause of a timeout.

## When diagnosis changes action

First use the two [calibration faults](../calibration/lag-plan.md). The sign producer is fixed or redrawn with equal probability. Under internal damage I each recorded symbol is independently replaced from m with probability $1-u$. Under external drift E the fixed producer's sign correlation over g boundaries is $u^{2g}$. The redrawn producer is independent in both. The fixed-producer likelihood for two surviving symbols at like senses is

$$
m_i m_j+k v_i v_j,\qquad
k_I=u^2,\quad k_E=u^{2g}.
$$

Apply a minus to the second term for unlike senses, including choices made in response to i. Deployment resets the sign and removes the calibration faults. For prior probability p of I independent of producer, the effective coefficient is $k=p u^2+(1-p)u^{2g}$. Conditional on i, the spaced observation can be simulated from the adjacent one by replacing the second symbol by a draw from m with probability $1-k/u^2$. This works for **both producers**. At zero u both records are already independent. If the task depends only on producer, any spaced policy can therefore be matched in expectation by a randomized adjacent policy. At least one deterministic policy does as well. This also applies if the slot can be released, since it can still be spent waiting.

For a separate use of the diagnosis, put the locked bit through two stores and a polarity contact after deployment. With I each store refreshes the answer from a fair bit with probability $1-u$. With E the contact reverses with probability $(1-u^2)/2$. The new errors are independent of earlier outcomes given fault. One sleeve fully protects the stores or the contact. Choosing correctly gives delivery fidelity c, otherwise

$$
c_0=\tfrac12+(c-\tfrac12)u^2.
$$

This counts accidental repairs. The selector acts before deployment. For each placement weight the joint masses of fixed and redraw by the respective answer fidelities and sum over faults to obtain x and y. With n deployment contacts the optimal contribution is $(x+y)V_n(x/(x+y))$ using the [previous survival value](../calibration/math.md#how-much-prior-confidence-is-needed). Include calibration survival and eligibility. Maximize over placement at each terminal record, then over timing and sense after each first letter. Global sign symmetry fixes the first sense. [Forward replay](route.py) applies the selected controller separately to both hidden worlds. The secondary excess recurrence checks the main case. The sleeve, fault model and decision circuitry are assumptions.

### Why the middle sample can change confidence alone

For three consecutive surviving tests let $w_i$ be the signed contrast $v_i/m_i$ for the actual command at that branch. Fair initial signs kill all odd products. In the fixed producer all terms except the first-last pair agree between I and E. Averaging over producers,

$$
P_I(i,j,k)-P_E(i,j,k)
=\tfrac12(u^2-u^4)m_i m_j m_k w_i w_k .
$$

At equal fault priors the largest correct fraction is one half plus a quarter of the summed absolute difference. Its value is

$$
\tfrac12+\tfrac18(u^2-u^4)\left(\sum_i|v_i|\right)^2 .
$$

The absolute contrasts are independent of orientation, even on adaptive branches. Endpoints alone attain this value. The posterior denominator can still change with j. The reduction in mean squared prediction error is the difference of the expected posterior variances, computed under fixed positive commands. Unequal priors remove the cancellation in the decision test.

With four or more slots at intermediate u the full sensor admits a strict advantage over using endpoints alone. For example fix the first gate closed and last contrast nonzero. Let only the second and last contrasts be nonzero. The two faults predict different probabilities for these words, while the aggregated endpoint masses agree. The triangle inequality is then strict. This argument also applies with a coarser informative sensor retaining C. The [separate expansion](order.py) pairs the times of each even subset in sorted order. Its coefficient under drift is $u^{2\sum(t_{2i}-t_{2i-1})}$ from the independent increments. Under write corruption it is u raised to the cardinality of the subset. Summing replies before maximizing each command respects causality.

## A stronger ambiguity

Now replace drift by a **temporary** refresh R of the applied sign. A background sign survives this operation unchanged. For each fixed sign and chosen command either a one-write fault I or an applied-sign refresh R gives the same observed kernel

$$
u(m_i+s v_i)+(1-u)m_i=m_i+s u v_i.
$$

Condition on the entire background sign path. Induction on equal local histories gives equality for any permitted adaptive sense, spacing, sensor choice and stopping rule with one stored record per fresh test. The result even holds with the background signs supplied. It requires the same future background dynamics and no access to the raw actuator before refresh. A direct reference written through the suspect store would expand the menu.

Split a raw result into L simultaneous writes. With R all outcomes agree. With I, conditional on raw x, each write has marginal $q_x(y)=u\,1_{x=y}+(1-u)m_y$. On each diagonal outcome y the I mass is bounded by the R mass because $q_x(y)^L\le q_x(y)$. Thus at equal priors a single disagreement flag is optimal. With probability g use a common refresh before the split instead. The identification probability is

$$
\tfrac12+\tfrac{1-g}{2}
\left(1-\sum_xm_x\sum_y q_x(y)^L\right).
$$

At L=2 the parenthesis simplifies to $(1-u^2)(1-\sum m_i^2)$. The same logic applies to a binary reduction before copying, using the reduced m. For the passive two-slot relay the additional correct deliveries per birth are $e b^2(c-c_0)$ times the improvement in identification. Two independent actuator contacts have no such advantage. Reset, independent destinations and the comparison circuit are supplied.

## Inferring rates without seeing signs

For the [rate experiment](rates-plan.md) let a be the persistent fraction of lives, d the nonnegative sign correlation per boundary in those lives, r the probability of retaining the applied sign and u that of retaining a written symbol. Other lives redraw. Conditional on the original sign, a returned binary cut $Z=(-1)^{\text{bit}}$ has mean $A+B r u s$ with calibrated $A,B$ from the raw table. Separate cohorts report the product of their cuts through one running parity bit. Survival gates are independent, so each output law has total mass $e b^4$. Absent reports are counted separately.

For positive parameters and a nonconstant, informative cut, write $P_0$ for the mean product of two simultaneous writes of one raw contact. Let $P_j$ be the two-test mean j slots apart. For four consecutive contacts let the mean be F. Then

$$
u^2=\frac{P_0-A^2}{1-A^2},\qquad
C_j=\frac{P_j-A^2}{B^2}=a(ru)^2d^j .
$$

Use $C_3=C_2^2/C_1$ to compute

$$
W=\frac{F-A^4-A^2 B^2(3C_1+2C_2+C_3)}{B^4}
=a(ru)^4d^2 .
$$

It follows that

$$
d=C_2/C_1,\qquad a=C_1^2/W,\qquad r^2=W/(u^2 C_2).
$$

The inversion concerns ensemble laws. Small denominators can make empirical estimation impractical. Gate-only readout has $B=0$. A zero factor can leave other parameters unidentified. A shared refresh of the raw symbol before the fork is inseparable from a change of r. A mixture of retentions d and $d/2$ in equal shares within the persistent population yields a reserved lag-three residual of $B^2a(ru)^2d^3/24$ above the geometric forecast. Some four-observable fits already leave the permitted parameter domain.

### Why four distinct contacts matter

Compare worlds 1 and 2 with $(a,r/2)$ and $(a/4,r)$, sharing d and u. All pair contrasts agree. Each distinct test contributes an emission law affine in the sign, even when its outcome is copied many times. Its constant term is independent of r and its signed part is proportional to r. With at most three distinct contacts all odd terms vanish and all remaining nonconstant terms depend on $ar^2$. Thus any such transcript has the same distribution in both worlds. With single writes, even arbitrarily many contacts cannot separate r and u individually.

At four consecutive positive commands the difference between complete word masses, world 2 minus world 1, is

$$
\frac{3}{16}a d^2 (ru)^4 \prod_{j=1}^4 v_{i_j}.
$$

The even parity of D favours world 2. Words with C tie. This one-bit rule preserves the full total variation distance $3a d^2(ru)^4(49/64)^4/32$. Parity of J gives only one sixteenth of this distance since the absolute binary contrast sum halves. A downstream independent flip with probability f after every parity update attenuates the signed distinction by $(1-2f)^4$. [Exact replay](rates.py) counts all 256 words and independently propagates the receiver state.

## The cost of an unfinished decision

Keep the unknown world fixed. Let $L(x)=P_2(x)/P_1(x)$ for the first receiver's word. Future receivers are independent conditional on the world. They bring a product of likelihood ratios R. Under equal priors, x requires the second verdict when $L(x)R>1$ and the first when it is below one. Equality allows either.

Two ordered ratios $l<h$ cannot share a message if and only if a permitted suffix satisfies

$$
1/h < R < 1/l .
$$

All histories have positive probability here. Losing a strict decision on any such continuation strictly reduces expected accuracy. A rare arrival therefore counts at any positive probability. If the extremes of an interval can share, all intermediate ratios can share. Sort and take the longest feasible initial block, then repeat. The block starts are mutually incompatible. Each adjacent pair has a strict witness that also separates the earlier start from every later one. This certifies the exact minimum even for noncontiguous codes. Randomization cannot beat it. The [witnesses](faultfuture.json) and [deeper search](faultlimit.json) use exact rational products. Suffixes need only their likelihoods. One is present, so shorter continuations are always included.

Distinct ratios always suffice. For eventual separation, suppose two available ratios $x<1<y$ have coprime reduced denominator of x and numerator of y. A relation $x^m y^n=1$ for positive integers would require those two integers raised to m and n to be equal, which is impossible. The log increments are incommensurable. Multiples of the positive log are dense modulo the absolute negative log by the irrational rotation argument (arbitrarily small nonzero steps follow by pigeonholing fractional parts). Using sufficiently large multiples permits subtraction of nonnegative multiples to approach any target log. Hence some finite product lies in every strict separating interval. This is a sufficient test, independent of the short witnesses.

For approximate scoring group the first-word masses into pairs $(x,y)$ for worlds 1 and 2. With second arrival probability t, the conditional contribution is

$$
\tfrac12\left((1-t)\max(x,y)+t\sum_j\max(xP_1(j),yP_2(j))\right).
$$

For a fixed decoder each message offers an affine value in the first likelihood after dividing by its first-world mass. The upper envelope assigns contiguous intervals, with arbitrary ties. Reoptimizing the decoder cannot decrease value. Thus some optimal code with any given budget is an interval code. [Dynamic programming](limit.py) sums the best last interval and the optimal remaining prefix. Subtract the resulting accuracy from full accuracy, then multiply by $e b^4$ to count losses per started pair when a first message is required. With one independent new birth $t=e b^4$.

A cut bound alone does not ensure the receiver can form the message. [Clocked synthesis](cell.py) starts with the terminal code and works backwards, merging prefixes with identical four-way transitions at the same time. It then reads the actual letters forwards from cell zero. At most $3^j+1$ states are needed after j letters before the fourth for a likelihood-based code, since every prefix containing C leads to the neutral likelihood. This prices live cell capacity. The tables, reference clock, receiver construction, maintenance and eventual decoder have separate costs.
