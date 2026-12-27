# Why an extra repair can damage the return

[Experiment](README.md) · [Plan](schedule-plan.md) · [Interval polynomials](segment.json) · [Schedules](schedule.json) · [Two-fault diagnosis](witness.json)

## Follow two faults

Keep the [same orbit](../ring.md), with 13 pair encounters per period. Number crossings from 1, bodies from 0, and columns from 1. Put a phase fault on body 0 column 1 immediately after crossing 1, and another on body 3 column 2 immediately after crossing 4. All other operations succeed. Ask for the full input on body 0 at period 12.

| Check schedule | Errors on the two columns at the first check | Logical error after that check | Logical error on body 1 at period 11 | Result |
|---|---|---|---|---|
| Period 11, then receiver | ZYZY and IIIZ | IIIZ | I | Perfect return |
| Periods 9 and 11, then receiver | ZYZI and IZIZ | IZII | Z | Phase error |

Each four-letter string is in body order. Y contains both X and Z components. At a check a component present on only one column is corrected. If present on both, the correction turns it into a logical error. Thus the remaining logical Pauli support is the **intersection** of the two propagated binary supports. Taking that intersection before the next collisions changes the result. By period 11 the whole input is on body 1, and the final period transfers it to 0. An error on body 3 alone at 11 is harmless for this question.

Move just the second fault to body 1 after crossing 2, keeping column 2. At period 9 the strings ZYZI and IIIZ have disjoint support and both are repaired. Wait until 11 and ZYZY and IZYI yield IZZI. This time the extra check saves the input.

These examples were selected **after** the schedule comparison. [Enumerating all two-fault patterns on distinct columns](witness.py) for the added period-nine check gives 487,872 newly fatal pairs and 260,190 rescued pairs. Another 202,818 fail in both. Same-column pairs always remain correctable here. The difference in Bell fidelity, with the extra check minus without it, is $-227682r^2+O(r^3)$. This agrees with the separate exact polynomial calculation. Higher orders matter already at $r=0.001$.

## What the bodies do

The Bell preparation starts at period 0 and the independent parity preparation at period 1. All runs stop at period 12. On this orbit each body encounters 7, 5, 5 or 9 partners per period, counting repeat meetings. A local counter initialized to zero advances reversibly at each encounter. At the final local encounter of each selected period it triggers both sets of checks after the noise. There are no further contacts on that body until the next period. Its check commutes with the remaining disjoint operations. This implements the same calculation as a common check at the boundary. The last read needs only the receiver and costs six bits for Bell recovery or three for parity.

Each internal cut consumes 24 blank bits. Additionally one may use local cyclic counters of lengths 84, 60, 60, 108 for the full flight (a total of 26 binary cells), an epoch alignment and a hardwired schedule, or four copies of an 11-bit mask. Use the transition out of the last counter value for the final wrap. The shorter flight uses 77, 55, 55, 99 and ten optional cuts. These numbers and the read time are prescribed. The local rule never sees a period label transmitted by the simulator. The route and counters could disagree after an unplanned contact.

## Results at 0.1% per participating spin

| Internal checks on all bodies | Check bits including receiver | Bell fidelity |
|---|---:|---:|
| None | 6 | 0.770984 |
| After 5 | 30 | 0.835753 |
| After 6 | 30 | 0.802837 |
| After 9 | 30 | 0.704055 |
| After 11 | 30 | 0.790418 |
| After 9 and 11 | 54 | 0.709035 |
| After 3, 5, 7 | 78 | 0.889798 |
| After 3, 6, 9 | 78 | 0.866047 |
| Every period | 270 | 0.949999 |

Across 2,048 Bell schedules there are 11,264 ways to add a cut. Exactly 256 lower fidelity at this rate. The 1,024 parity schedules have 67 such losses. Of the schedules with one internal cut, period 5 is uniquely best for Bell recovery. Equal spacing misses this. Treating the corrected components as independent would score cuts 9, 10 and 11 at 0.476148 instead of 0.710985.

At 1% even the best whole-period schedule only reaches 0.265997 Bell fidelity. The original four spins reach 0.359190. At 3% the best Bell schedule uses just one internal cut and sits within $3\times10^{-7}$ of complete loss. At every nonzero tested rate immediate ideal phase checks outperform all whole-period schedules. This is a grid comparison on a selected orbit.

## Exact expectation for correlated damage

Start a segment with the blocks in their code spaces, possibly carrying logical Pauli errors. Conjugate the desired input Pauli through the ideal orbit to the end of the segment. This operator is used only in the analysis. It specifies $m$ binary error components which would reverse the sign, counting both components for each Y. For each possible physical Z on a **single** column propagate it forward from its actual location to the segment end. Retain the selected components as a mask $v$. For a subset $u$ let $h(u)$ count masks with odd dot product with $u$. Its sign expectation on one rail is $t^{h(u)}$, $t=1-2r$. One error can alter several components. The marginal counts alone lose that information.

For one selected component let $z$ be its seven-column error pattern. The [local correction](block.md) leaves sign

$$(-1)^{f(z)}=(-1)^{|z|}(2[Hz=0]-1)
=\sum_{\lambda\in\mathbb F_2^3} c_\lambda(-1)^{(\mathbf1+H^T\lambda)\cdot z},
\qquad c_0=-3/4,\quad c_{\lambda\ne0}=1/4.$$

Choose one $\lambda$ for each of the $m$ components. Stacking them gives a binary map $L$ from three bits to $m$ bits. For each physical column labeled by $a\ne0$ the sign required is $u=\mathbf1+La$. Columns are independent. With $z(L)$ the number of zero rows, the expectation is

$$E(t)=4^{-m}\sum_L(-3)^{z(L)}
  t^{\sum_{a\ne0} h(\mathbf1+La)}.$$

[Two implementations](segment.py) sum every map and independently group by image. A dimension-$d$ image admits $\prod_{j=0}^{d-1}(8-2^j)$ such maps. Each image element occurs $2^{3-d}$ times before removing the zero input. The image determines which rows vanish. Integer coefficients agree for all 234 intervals and axes. The linear error term vanishes. The quadratic loss in sign divided by two counts exactly the two-column faults with an odd number of shared selected components.

Full checks return the blocks to the code after each segment, so future *new* logical errors are independent of past ones in this Pauli model. Multiply the segment expectations along each axis and combine as $(1+E_X+E_Y+E_Z)/4$ or $(1+E_X)/2$ for the shorter parity run. A common whole-block flip stays logical through every segment, recovering the original counts for all masks.

[Ranking](schedule.py) uses integers. For $t=n/d$ the denominator $(2^{16}d^{182})^\ell$ suffices for $\ell$ periods with at most eight components and 182 candidate phase errors per period. Every product over a full trajectory thus has a common denominator. The displayed scores and differences are rounded after ranking. The independent-marginal adverse comparison uses floating point. The archive retains optima, worst cases, ties, best balanced partitions at each budget, extra-cut losses and examples of the largest marginal bias. The polynomials and masks reproduce every intermediate score.
