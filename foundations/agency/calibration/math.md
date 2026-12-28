# What a receiver can learn about its own control

[Findings](README.md) · [Trials and reproduction](runs.md) · [Resource inventory](inventory.json)

## Physical preparation

Keep [the original sequence of contacts](../reliance/math.md#one-trial-of-the-apparatus). Both bodies first reached energy four and the donor saw no movement. The event has probability $9/1024$. The donor locks its report. The recipient has erased its first evidence and has independent initial polarity. A surviving delivery is correct with probability $121/144$, independently of the subsequent sign and supplies. All other births score zero. Multiply the conditional live probabilities below by $(9/1024)(121/144)$ to obtain correct deliveries per birth. No score, hidden sign or producer label returns to a controller.

One receiver carries that answer through H stations with $3H$ units of transport fuel. Each station supplies a prepared body with energy four, maintenance five or six, local switch matched to the starting polarity, a six-unit pulse, masks, diagnostic and drains. A fresh station replaces the reserves of a surviving receiver. Waiting survives with probability $b=7/8$. A flagged trip spends three transport units and one local energy. At this fuel stock a flag can implement the binary route. On closed gates wait. The closed reply is uninformative and a closed trip followed by waiting has the same survival as idling. On open gates steer using the proposed sign or its opposite. The menu and accessible local histories are those of the [earlier control](../reliance/protocol.md).

At birth choose a producer. With probability p it holds an initially fair reversal fixed. Otherwise it draws a fresh fair reversal at every station. Neither producer changes within a lifetime. Before actuation the two-pass reply has exactly the same distribution in both worlds. A steering attempt first reaches the hidden reversal through its mechanical consequences.

A test load is a separate prepared actuator using that station's reversal. The subject takes its own independent passive pulse. An open test yields a live miss M, live movement J or timeout D. A closed gate yields C regardless of load condition. No spare returns, even on C. Assume a reliable local timeout, no second action that round and no carryover of spent reserves. The load, return of status, clock and stores are additional hardware. Test, act or skip is chosen before the gate. A trip that never steers or tests is equivalent for value to a skip. The sensor on the test assembly can retain all four symbols, merge M and J into life, merge M and D into no hit, or report only gate status.

## Live histories

Here are counts for a positive open command. Use the first two columns for the two fixed signs. The last column averages them anew on each round. Interchanging the signs swaps the first two columns.

| Observed branch | Aligned | Reversed | Redrawn |
|---|---:|---:|---:|
| Closed gate, passive subject lives | 28 | 28 | 28 |
| Open, steered actuator lives without movement | 112 | 14 | 63 |
| Open, steered actuator lives with movement | 98 | 0 | 49 |
| Open, actuator dies | 14 | 210 | 112 |

Counts are per 256. Acting on oneself uses the first three rows only. For a test use all four, replace 28 by 32 on the closed branch, and multiply every row by the subject's independent survival b. This includes failed commands that the receiver could never have reported from its own body. [Forward execution](forward.py) reconstructs the rows from the physical gate and reserve laws, including the two maintenance levels, and compares a [fixed tape of private tickets](../reliance/edge.py).

Let $(x,y,z)$ be relative masses for the three columns, initially proportional to $(p,p,2(1-p))$. For each local outcome, multiply componentwise by its live row. Add the rows of indistinguishable outcomes **before** choosing the next rule. Spending a spare reduces stock by one. The [planner](policy.py) backs up a triple of conditional probabilities, using the same denominator $2048^h$ for h future rounds. Every continuation maximizes its own weighted sum. Induction on h proves optimality over local histories for the stated menu. Random mixtures cannot exceed the largest deterministic value. A clocked table merges states with the same rule and the same outgoing edges. The table reads only a local symbol.

## How much prior confidence is needed?

Under independent redraws each open command on oneself survives with probability $1/2$, strictly below b. Every policy that risks one on a reachable branch loses against waiting on that producer. Waiting for all H rounds is a guarantee for either producer. With no spare, the distribution up to the first open command is independent of the producer. No safe observational prelude can justify that first gamble on the worst case.

For a fixed controller with average live score S under the fixed producer and R under redraws, the gain from acting is $pS+(1-p)R-b^H$. When $S>b^H$ this line crosses at $(b^H-R)/(S-R)$. Start at $p=1$, take an optimal improving line, then optimize at its root. Each strict improvement gives a smaller root. There are finitely many policies. The first tie with passive receipt certifies the smallest possible root, since every line starts at or below zero gain. The [threshold sweep](signmix.json) retains the last improving line and exact root.

A [second calculation](lag.py) uses a scalar excess over waiting. Scale this excess on the unnormalized population by $256^h$. Write $g=G_{h-1}$ with $G_0=0$. Waiting now returns $224g(x,y,z)$. Positive steering returns

$$
(14x-182y-84z)224^{h-1}+28g(x,y,z)
 +g(112x,14y,63z)+g(98x,0,49z).
$$

The first term is the immediate change in surviving mass followed by passive receipt. Erasing J replaces the last two terms by $g(210x,14y,112z)$. Maximize over waiting and both senses. This checks the no-spare thresholds independently of the planner and its policy tables. Both computations assume the same physical counts.

## What one expendable body buys

For H=2 a single paid test gives no information about the producer in isolation. It can still reveal the sign if there is no intervening reset. Given an open first gate, J has probability $7/32$ and fixes the favourable sign under the fixed law. D has probability $1/2$ and favours the opposite sign at $15/16$. M alone favours the original sign at $8/9$. Under redraws all three give a fair next sign. On the last open contact the steering threshold is $13/14$. Therefore J warrants steering precisely for $p>6/7$ and D for $p>48/49$. M never suffices. Merged survival has the same confidence as D in the opposite direction.

Let $[x]_+=\max(0,x)$. The live probability with a full test is

$$
b^2\left[1+\frac7{128}\left(\frac7{32}[7p-6]_+
+\frac12[49p/8-6]_+\right)\right].
$$

For the hit sensor drop the second term inside the parentheses. For the life sensor keep only twice that second term. [Trial loads](trialload.json) check the thresholds and compare longer policies. If fitting the whole apparatus risks an independent one-time loss l, the break-even l is $1-V_{\rm bare}/V_{\rm equipped}$. This is an extra failure model. Fuel, bodies and time remain separate costs.

## Learning the law after the sign is replaced

A calibration block consumes k stations and loads. After it ends the deployment sign is newly drawn, including under the fixed producer. The producer alone continues. At the changeover the three masses are proportional to $(x+y,x+y,2z)$. Each surviving calibration history has the same independent survival multiplier $b^k$ at fixed k. With adaptive stopping keep the appropriate length on every path. [Stopping program](stop.py) compares immediate deployment against using a further station in either sense, with fewer expected loads breaking value ties. Its separate forward pass propagates the producer masses under the frozen observation table. Its replay draws the calibration history, including stopping, from the intact prior mixture independently of the actual producer. This preserves the distribution of releases and removes their association with the task law.

For a stored calibration symbol i define $m_i$ as its probability with a fair sign conditional on the subject surviving, and $s_i$ as the difference of the two sign likelihoods divided by their sum. For the positive sense the full sensor gives

| i | C | M | J | D |
|---|---:|---:|---:|---:|
| $m_i$ | 1/8 | 63/256 | 49/256 | 7/16 |
| $s_i$ | 0 | 7/9 | 1 | −7/8 |

The opposite sense negates the contrasts. For two fixed positive tests the joint symbol probabilities are $m_i m_j(1+s_i s_j)$ under fixed and $m_i m_j$ under redraws. For adaptive senses, evaluate the signs along the realized record. Every deterministic choice probability is common to both hypotheses. Neither test alone names the producer. With equal priors the probability of correct classification is

$$
\frac12+\frac14\left(\sum_i m_i |s_i|\right)^2.
$$

Pooling M and J preserves the sum, since they have the same sign. It destroys the decisive likelihood ratio. At 18 deployment stations the [prior cut](signmix.json) is exactly $4131270662682207879168/6203501949851153799649$. Only two J readings at like senses raise the fixed-producer posterior above it, to $2/3$. Even the next possible absolute product $7/8$ falls short. The JJ branch has mass $7203/131072$ among calibration survivors. Its identity can be stored in a running one-bit conjunction. A subsequent deployment still needs its own controller.

For k tests the likelihood ratio against independent redraws is

$$
L=\frac12\left(\prod_i(1+s_i)+\prod_i(1-s_i)\right)
\le \frac{(1+u)^k+(1-u)^k}{2},
$$

where $u=\max|s_i|$. Expand in even products and bound each by its absolute maximum. The bound is attained by repeating an extreme symbol with consistent orientation. It holds for every adaptive transcript and every stopping length. For the full and hit sensors $u=1$, so $L\le2^{k-1}$ for $k\ge1$. With a fair prior a strict gain is possible exactly when the best posterior $L/(1+L)$ exceeds the deployment threshold. Choose passive receipt on every other branch. The converse follows by summing conditional values. Thus no adaptive calibration with a single subsequent deployment can beat passive through a total of 17 slots. At 18 a full sensor can succeed with 3, 4, 5 or 6 tests. These are existence statements. The size of the gain depends on how often the evidence arrives.

## Why the first memory needs three states for two goals

Now restrict **only** the symbol crossing from the first test to the second. Its value also fixes the second sense. The second sensor is full. For any deterministic encoding, replace the first contrast by its average within the stored cell. For the best naming accuracy every cell with nonzero contrast must avoid cancellation between positive and negative first readings. A binary classifier can separate D from M and J, with C assigned arbitrarily. For any strict delivery gain at 18 deployment stations, a cell must isolate J. Even grouping J with C drops its contrast below the required value. M, D and every other nonsingleton mixture fall short. With two cells the other cell then mixes conflicting signs. The two goals are incompatible at their unrestricted optima. Three cells can store J, D and the pair M/C. Private randomization cannot attain both extremes if no deterministic component can.

Let $a=49/256$, $p_*$ be the deployment threshold and $U=p_* /(1-p_*)-1$. A symmetric bit flip of probability $e\in[0,1/2]$ leaves the best positive contrast of the isolated J cell at

$$
\frac{(1-2e)a}{e+(1-2e)a}.
$$

Every other partition only mixes its original cell contrasts under noise. It could not reach U even without noise. Thus the exact boundary is $e_*=a(1-U)/(U+2a(1-U))$. Equality ties passive. The [enumeration](bituse.json) checks both sides to within $10^{-18}$. Storage reliability and calibration of the external system are independently supplied resources.

## The same record from different faults

The [timing intervention](lag-plan.md) restricts access to the stored output of each paid test. Both producers later start deployment with a fresh fair sign. The faults apply to calibration alone. Let $\ell$ be the number of clock boundaries between two tests. Use signs $s_i,s_j$ for the selected senses along each observed branch.

* If each calibration write independently replaces its symbol with an independent sample from m with probability $1-u$, then each signed contrast becomes $us_i$. Under the fixed producer the joint mass is $m_i m_j(1+u^2s_i s_j)$. The stored symbol holds during an idle slot.
* With perfect storage but a reversal at each boundary with probability $(1-u^2)/2$, the expected sign product is $u^{2\ell}$. The joint mass becomes $m_i m_j(1+u^{2\ell}s_i s_j)$ under this producer.
* Under redraws both give $m_i m_j$. Marginalizing over the second symbol gives the same first-symbol probabilities, including on paths ending before a second test.

At $\ell=1$ the laws agree even conditional on the producer. Second commands are functions of the stored first outcome. Equal histories therefore lead to identical distributions of subsequent actions and deliveries under the same controller. At $\ell=2$ the total variation distance on the equal-prior mixture, conditional on surviving calibration, is

$$
\frac{u^2-u^4}{4}\left(\sum_i m_i|s_i|\right)^2 .
$$

Moving the idle station preserves the passive survival factor $b^3$. For two J results at like senses the posterior on the fixed producer is $(1+c)/(2+c)$ with $c=u^2$ or $u^4$. At $u=499/500$ these lie on opposite sides of the 18-station threshold. Other outcomes cannot cross. [Direct propagation](lag.py) updates both hidden sign masses at each boundary. An independent check multiplies the excess at that posterior by $b^3 a^2(2+c)/2$. The results concern the distribution of accessible records. They do not give a single receiver certainty about the cause of one error.
