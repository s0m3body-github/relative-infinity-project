# What the four plotted means could require of memory

[The question and measurements](README.md) · [Calculation](memory.py) · [All cases](results.json)

Suppose an observer hears one of two orders, SL or LS, and gets the question after retention. At that time the state $X$ includes every signal that can still help the observer answer, including a returning sound, motor preparation or a record in another subsystem. The decoder receives $X$ and the requested position. It can use private noise. It has no separate route to the order label.

Let $P$ and $Q$ be the distributions of $X$ after SL and LS. Assume the question gives no advance information about the requested item and the same two state distributions serve either question. Put $v=\mathrm{TV}(P,Q)$, the largest difference in probability the two distributions give any event. Identical distributions give zero. Perfectly distinguishable orders give one. This is a property of a model for repeated trials. Substituting graph readings for exact expectations is a conditional calculation. No participant-level sampling distribution is available here.

## A bounded readout with selective omissions

For each question $c$, let $d_c$ be the absolute difference of the two published means divided by a hypothetical response ceiling $U$. Assume all outputs, including those omitted, lie between zero and $U$. A decoder shared by both orders cannot separate mean outputs by more than $Uv$ before selection. To see this, integrate the difference of the probabilities of exceeding each threshold from zero to $U$.

Suppose at most a fraction $q<1$ of the responses to **each** order and question is lost. Arbitrary selection by order, question and output is allowed. Top up smaller losses to $q$ by uniform deletion in that cell, which preserves the selected mean. In units of $U$, an observed mean $m$ then allows an original mean between $(1-q)m$ and $(1-q)m+q$. Consequently

$$
v_{\min}=\max\{0,(1-q)\max_c d_c-q\}.
$$

**Why equality is possible.** For each question choose closest points of the two intervals of possible original means. Use binary outputs zero and $U$, with the chosen points as probabilities of the upper endpoint. Put mass $1-v_{\min}$ on a common state and mass $v_{\min}$ on a distinct state for each order. For each question let the common state supply the smaller chosen probability, capped at its mass. The two order-specific states supply the remainders. Each remainder fits because the two chosen probabilities differ by at most $v_{\min}$. Delete the required mass at each endpoint to obtain the observed means. The same three states serve both questions.

A second calculation uses four possible pairs of binary answers. It minimizes half the sum of absolute differences of their weights across the two orders. Each query has its own accepted submass for each answer pair. An arbitrary bounded duration can be replaced by a binary draw with the same conditional mean, using a fresh random threshold. The linear program checks the construction independently. Neither construction tries to fit the shape of the observed distributions.

| Assumed ceiling $U$ | Minimum $v$ with complete data | If each cell loses at most 3.19% | Loss cap at which $v=0$ first fits |
|---|---:|---:|---:|
| 2.08 s | 0.383 | 0.339 | 27.7% |
| 3.12 s | 0.256 | 0.216 | 20.4% |
| 4.16 s | 0.192 | 0.154 | 16.1% |
| 6.24 s | 0.128 | 0.092 | 11.3% |

The ceilings are sensitivity choices. Neither the longest target nor the sequence total is a documented bound on key-press intervals. The paper reports about 3.19% of trials removed on average for misrecall, **not a per-cell cap**. Wrong click handling and participant selection are separate. The table cannot rule out selection in the actual experiment.

With just a bound $B$ on the **sum** of the four loss fractions, a weaker lower bound is $\max(0,d_1-B,d_2-B,(d_1+d_2-B)/2)$. This follows because each selected mean can move by at most its loss fraction times $U$. It also works for equally weighted people with individual caps, averaging the bounds on state distances and loss fractions over the same people. As a sensitivity check, distribute the entire 3.19% loss budget of 12 equally weighted trial conditions over the four of interest, so $B=12(0.0319)$. At $U=3.12$ the central readings give 0.056, and the wide rectangles give zero. Allow the corresponding budget of 16 equally weighted item conditions instead and even the central lower bound is zero. Neither weighting is established by the available data.

## Two states without a response ceiling

This check followed the observation that the last three ceilings gave the same two-state result. Assume no selection, nonnegative responses and **exactly two possible records with one fixed decoder**. The two mean vectors must lie on the segment joining the two decoder output vectors. The distance between the probabilities of record one is the fraction of that segment occupied by the observed difference. To minimize the distance, extend the segment in both directions until it hits the boundary of the nonnegative quadrant.

The two changes have opposite signs. One end hits the first axis and the other hits the second. For each question write $l_c,h_c$ for the smaller and larger mean. The two extensions, in units of the original segment, have lengths $l_c/(h_c-l_c)$. Hence

$$
v_{\min,2}=\left(1+\frac{l_1}{h_1-l_1}+\frac{l_2}{h_2-l_2}\right)^{-1}.
$$

The central readings give **0.259**. The original rectangles give 0.176–0.343 and the doubled rectangles give 0.090–0.426. For the central fit, one record would produce (0, 2.893) seconds and the other (3.080, 0). Give the latter probability 0.372 after SL and 0.631 after LS. This extreme example attains the bound up to rounding. Zero-time reproductions are mathematical endpoints. Strictly positive times can approach the bound.

A third state changes the answer. With no ceiling, the common state can return zero almost always. Very rare order-specific states can return very long durations. Letting $U$ grow in the first construction takes the distance as close to zero as desired. The observed four means alone cannot exclude that mechanism. The full response distributions could.

This two-state bound is for a **single decoder**. A population with different personal decoders, or an extra reference shared between encoding and retrieval, can violate the two-state premise even if each listener writes only one new bit. No lower bound on an individual listener's memory follows from the pooled plot.
