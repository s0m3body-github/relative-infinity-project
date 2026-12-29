# Physical choice of a second probe

[Findings](README.md) · [Evidence](runs.md) · [Earlier likelihood and reserve law](../odds/math.md)

## Two visits and one answer

Let $W=0$ mean replacement of the contact type between visits and $W=1$ persistence, drawn once per life with $\Pr(W=1)=w$. Fresh slots are independent given $W$. Write $p$ for the reliable fraction of the forward contact and $b$ for the return. A reliable transmission is accurate and a bad one independently replaces the sign with a fair sign. For a known input this is equivalent to multiplying it by an error sign. With $t=(1-p)/2$ the two forward errors have probabilities

| Flips | Reset | Persistent |
|---|---:|---:|
| Neither | $(1-t)^2$ | $1-3t/2$ |
| First only | $t(1-t)$ | $t/2$ |
| Second only | $t(1-t)$ | $t/2$ |
| Both | $t^2$ | $t/2$ |

For example, at persistence a double flip requires the bad type and two unfavorable independent replacements. If an event has probability $u$ then the positive reply probability given return is $h(u)=(1-b)/2+bu$. For reply probability $r$ the local receipt probabilities are $(1-r,r[1-h(u)],rh(u))$ in order silence, minus, plus. All use the same return law for the two hypotheses. The sign circuit gets only the received signs. The receiver has no route to clean gate outputs or error tickets.

### When do distinct gates matter?

Label equality **E**, double flip **D**, one particular mismatch **M** and no flip **U**. A fixed station with a positive answer only on two negative inputs implements D, M and U by changing what the sender emits. The two orientations of M have the same probabilities. Up to output reversal the other gates are constant, read one input, or test equality. A single input is uninformative about $W$. This exhausts the 16 gates and four input pairs under the two-visit contract. Random gate choices independent of hidden state can be conditioned on at the receiver for an upper bound.

For E the positive probabilities change from $x=h(1-2t+2t^2)$ to $y=h(1-t)$. A local filter that emits positive with probabilities $l$ and $l+d$ on negative and positive replies realizes the pair $(l+dx,l+dy)$ when both filter probabilities are in $[0,1]$. It preserves silence. For $0<p<1$ and $b>0$, matching D, M or U requires the following values.

| Target | $d$ | $l$ |
|---|---:|---:|
| D | $1/2$ | $(1-b)/4-bp/2$ |
| M | $-1/2$ | $(3-b)/4$ |
| U | $1/2$ | $(1-b)/4+bp/2$ |

Only D can fail. The exact condition for impossibility is **$b(1+2p)>1$**. With positive return probability this failure persists if the filter can also randomize silence. The likelihood ratio of D on a positive exceeds $y/x$, the largest input likelihood ratio. A randomized output is a weighted average of input likelihood ratios with nonnegative weights. Conversely D cannot simulate E in that case, since E separates the two reply distributions twice as much in total variation. At $p=0,1$ or $b=0$ there is no information about $W$.

Thus with a freely programmable station and arbitrary private mixing, E and D suffice for all later action comparisons that retain the observations. At $p=b=1/2$ even D can be simulated by E. This exclusion depends on the permitted interactions. It does not authorize removal of raw setting records when the receiver uses those records as memory.

## Optimizing without revealing the environment

A policy has two scores indexed by $W$. The upper convex frontier represents every permitted mixture with undominated scores. For free practice use terminal vectors $(1,0),(0,1)$ for deciding reset or persistence. If the false-positive and miss costs are $c,4-c$, the largest shortfall is $\max(c(1-x),(4-c)(1-y))$ for the two conditional success probabilities $(x,y)$. For paid practice use the earlier one-round menu at $p=1/2$. Minimize $\max(O_0-x,O_1-y)$ for task contrasts $(x,y)$ against a regime-informed skipper with the same waiting time.

Both paid slots have an independent supply pulse and shocks whether used or skipped. The receiver starts with reserves $(e,m)$ in $1,\ldots,8$. Prepayment of one for recording routine probes, or three with dedicated contacts, requires positive remaining energy. Six units replenish one reserve, chosen fairly, capped at eight. Both then lose two. Independently energy loses two with probability 1/4 and maintenance loses one with probability 3/4. Both must stay positive. Each new (6,6) station prepays two, giving availability 7/8. This does not depend on the response. A dead receiver earns zero contrast. The task pays the [original charges](../odds/math.md#charging-the-receiver) for keeping, sending, optional copying and optional pilot, with a separate full backup. Pilot trust is independent of the practice return calibration. The final probability per birth is

$$
1/2+t_0^2 g C,\qquad t_0=(9/1024)(7/8)^4,
$$

where $C$ includes every start and $g$ is the [preserved excess over chance](../preservation/math.md). These two prior qualification gates explain the tiny absolute improvements. Original survival has no direct reward.

For a receipt kernel $K$ define $\mathcal A_K(V)$ by scaling each continuation pair in $V$ coordinatewise by the two probabilities of each symbol and summing the resulting sets over symbols. The sum permits an independent choice after each observable result. Let $U$ form the upper hull of a union. At a fixed first post-round reserve let $V_j$ already include the second payment, mortality, second signal and terminal choice for action $j$, including skip. The possible second decisions are

$$
\begin{aligned}
\text{full} &= \mathcal A_K(U_j V_j),\\
\text{open} &= U_j\mathcal A_K(V_j),\\
\text{timing only} &= U_{j\ne0}\mathcal A_K(U(V_0,V_j)),\\
\text{probe only} &= U(\mathcal A_K(V_0),\mathcal A_K(U_{j\ne0}V_j)).
\end{aligned}
$$

With no affordable question only skip remains. Sum the first reserve branches, union over the first instruments and optionally take the hull over immutable hardware at birth. In particular open can use **both** marks at delivery. Its reserve and first instrument are available when scheduling the second. It may also choose different schedules after different birth lottery results. The only prohibited arrow goes from the first mark to the next physical choice. Reversing the order of summation and maximization isolates that arrow.

The free experiment iterates the first recursion for the requested depth. Open schedules there reduce to multisets because the sign likelihoods multiply independently given $W$. A second dynamic program propagates unnormalized error costs at the supporting prevalence. The paid solver uses integer masses on a common denominator $2^{20}(32\cdot4096)^2$. Reconstructing the selected policies at a supporting prevalence, maximizing tied values toward each regime, then mixing the two extremal policies at birth independently checks the reported shortfalls. The [forward pass](router.py) uses the actual station, reserves and deployment tickets.

## A deterministic witness

For each stronger comparison let $w_*$ support the optimal open frontier. Select a deterministic exceptional-input gate program maximizing its mean contrast at $w_*$. Store the resulting terminal rules. For fixed program scores $(a_0,a_1)$ and each open frontier point $(x,y)$, intersect

$$
(1-w)(a_0-x)+w(a_1-y)>0.
$$

Linearity makes this sufficient even against arbitrary mixtures and a competitor that retunes at every $w$. The intervals in the [findings](README.md) are the exact intersections. A controller ignorant of which receipt occurred, even if it recovers that receipt for delivery, cannot beat the open frontier. At the two design points some distinction must reach the second question. A binary distinction suffices in the supplied apparatus. This lower bound concerns the feedback signal. It makes no claim that a dedicated register is the only way to carry it.

Both compilations agree on all reachable entries. In the bought branch the pilot at energy five activates after D followed by positive, or M followed by silence or negative. M was issued exactly on a positive first mark. That is exclusive OR of the two positive indicators. When skipping, the corresponding pilot at six depends on the first indicator alone. This yields the [single-bit implementation](latch.py). No arithmetic with $w$ or $b$ occurs during execution.

### Calibration errors

For a fixed controller the expected score is separately affine in the five probabilities $(w,b_1,b_2,r_1,r_2)$. Each appears in one independent draw at most, including on branches terminated early. Every fixed competing tree has the same property. The difference on a box is a convex interpolation of the 32 corner differences. At each corner optimize the competing tree anew and use its score to bound every fixed competitor there. A positive minimum certifies all interior points against any retuning. This avoids treating the maximized competing score itself as affine.

| Center $(w,b_1=b_2,r_1=r_2)$ | Certified simultaneous half-width | Lowest gain per birth in the box | Rejected wider half-width |
|---|---:|---:|---:|
| $(179553/247213,3/4,7/8)$ | $2^{-12}$ | approximately $2.33\times10^{-14}$ | $2^{-11}$ |
| $(13879/19083,7/8,7/8)$ | $2^{-16}$ | approximately $3.06\times10^{-15}$ | $2^{-15}$ |

These are tested widths. The true supremum is not located. Changes in $r_i$ are additional availability assumptions. There is no claim to a common protective range for correlated errors.

### Severing a connection

The receiver's first reserve read is independent of the sign conditional on the installed first question and the regime. For the matched wire, draw independently from the first receipt law mixed with reference weight $w_*$. For the within-regime wire, use the actual $W$ to sample an independent first mark. This last external intervention maintains the second-question distribution for each $W$. The action still has the same charge. The unperturbed receiver is never given $W$. Matching conditional frequencies is weaker than keeping the relation to the receiver's own mark.

For a full register the terminal decoder can see its true first mark and actual command. Independent routing adds no further regime information conditional on that mark. A redraw within the regime can carry additional evidence. The reported within-regime control freezes inference. For the smaller one-bit decoder no command copy survives. A flip at one specified location with probability $f$ interpolates between the ordinary value $C$ and the always-flipped value $C_f$. When the latter is lower, the crossing against a clean competitor of value $R$ is $(C-R)/(C-C_f)$. No joint fault tolerance is implied.

### Is the question itself memory?

After first receipt $i$, send a second question $j(i)$ when payment is already committed. A readable command partitions the first receipt by its setting. If even the command is erased the only remaining second-reply law is $\sum_i K_1(i\mid W)K_{j(i)}(o\mid W)$. Enumerate the maps, retaining death and the no-transmission branch. For the physical pulse comparison the two mismatch orientations are distinct controls. On an equality station the receiver can choose any of the four pulse pairs and use the known product to undo its polarity. Three pairs suffice to record silence, minus and plus while taking the same statistical measurement. This trades the dedicated receipt for two persistent command signs. When the second probe is skipped there is no such log.
