# Can extra local readings replace a distance measurement?

[Prediction](cadence-plan.md) · [Physical records and failed first score](cadence-original.json) · [Corrected decisions](rescore.json) · [Final groups and precision check](margin.json)

The [earlier age study](age.md) had trouble separating travel distance from a head start. Here the local station uses the same four-turn observation interval and the same intensity precision. It spends more memory on **what happens between turns**. The calibrated receiver correctly classified both ages at all 32 new distances. One case was close enough to turn into a tie with a one-unit change.

## What was withheld

As before, calibrate on integer separations 52 through 68 at pitch 1/16. The two histories differ by seven units of actual evolution before the receiver joins. Use pitch 1/32 at distances 52.25, 52.75 and every succeeding half unit through 67.75. Both ages at each distance give 64 decisions. No quarter-offset flight contributed to the calibration. The [plan](cadence-push.json) required at least 60 correct and a strict improvement over the five whole-turn readings to credit extra memory.

At the receiver store four phase directions defined by its own initial complex value, rotated by multiples of $\pi/2$. Apply the same [local crossing rule](contact.md) to each ray. Use quarter turns numbered 48 through 64 inclusive. This is equivalent to observing between the 12th and 16th returns to the first ray. Keep the 17 intensities rounded to $10^{-5}$. The first sample alone, every fourth sample, and the five indices 48, 51, 55, 60 and 64 form the shorter controls. The new whole turns reproduced the old unrounded readings within $1.29\times10^{-14}$ on common inputs.

Interpolate calibrated intensities at spacings of 1/64 over the known distance interval. Use either two enclosing nodes or four consecutive nodes, centred on the enclosing interval where possible. Round again. For each age take the least maximum-coordinate discrepancy over all 1,025 possible distances. The smaller of the two minima wins. A tie earns no credit. Only the known-distance control restricts each search to the supplied true separation. The age label enters evaluation of the answer alone.

## Held-out results

| Calibration and access | First only | Five whole turns | Five uneven readings | All 17 |
|---|---:|---:|---:|---:|
| Linear, distance withheld | 25/64 | 58/64 | 54/64 | 60/64 |
| Cubic, distance withheld | 24/64 | 60/64 | 57/64 | **64/64** |
| Cubic, distance supplied | 63/64 | 64/64 | 64/64 | 64/64 |

With the distance withheld, the five whole turns produced wrong answers at 53.25 and 54.25, and ties at 53.75 and 56.75, all for the fresh sender. The 17-reading record resolved all four. Extra sampling helped under the declared comparison. We have no lower bound of 17 on the number required.

The calibration is large compared with the receiving record. It uses 34 training flights, each with 17 readings for the full receiver, and a comparison over two banks of interpolated vectors. This computation and the ideal counter have no modelled energy cost. We have yet to build the memory and comparison from matter that participates in the experiment.

| Further check, cubic with 17 readings | Distance withheld | Distance supplied |
|---|---:|---:|
| Previously used whole distances | 34/34 | 34/34 |
| Previously used half offsets | 32/32 | 32/32 |
| Half-step solver, eight reserved distances | 16/16 | 16/16 |
| No phase alignment | 16/16 | 16/16 |
| Extended taper | 15/16 | 16/16 |
| Half radial start | 9/16 | 16/16 |
| Reversed radial start | 9/16 | **0/16** |

Reversing the start breaks even the range-informed calibration. The comparison recognizes the consequences of a particular launch. It cannot supply the age of an arbitrary oscillator.

## How close was the closest call?

Define margin as the distance to the nearest wrong-age template minus that to the nearest correct one, in quantization units. The smallest margins with cubic interpolation on the 17 readings were **1 without range and 478 with range**. The older case at 56.75 had distances 32 to the fresh bank and 31 to the older bank. A change of +1 at quarter turn 48, −1 at 49 or +1 at 62 produced a tie. These were the only ties in 2,176 one-coordinate changes by one unit. None produced a wrong age.

The [post hoc test](margin-plan.md) also allows every coordinate to change independently by one unit, with calibration held fixed. Here is a finite way to certify the outcome.

1. For a record $x$ let $c$ be its distance to the nearest correct template. Both distances are 1-Lipschitz in the maximum norm by the triangle inequality. A margin greater than two protects the decision. Only two records require a further check.
2. For each wrong template $w$, write $d=\|x-w\|_\infty$. To admit a tie take $q=0$, and for a strict reversal take $q=1$. Enumerate integers $\max(0,d-1)\le r\le\min(d+1,c+1-q)$. If a failure exists, the actual distance to the winning rival is among these possibilities.
3. At coordinate $i$ permit $y_i=x_i-1,x_i,x_i+1$ only when $|y_i-w_i|\le r$. Each choice marks every correct template $a$ for which $|y_i-a_i|\ge r+q$. Combine marks by union across coordinates, retaining one witness per attainable set. A set covering the entire correct bank is necessary and sufficient. It gives a record at distance at most $r$ from the rival and at least $r+q$ from every correct template.

The [exact search](margin_study.py) leaves **63 strict correct decisions**, one case that can tie and **no possible strict reversal** on these 64 vectors. It says nothing about changes to the calibration, a correlated clock error before rounding, or other physical preparations.

## Two corrections

The initial Lagrange formula failed its cubic fixture. We [preserved the failure](correction.md), corrected the index, and rescored the original field records. Rational Lagrange weights and independent forward differences agreed on 69,700 interpolated entries. A separate distance calculation verified all 2,520 decisions, margins and nearest ranges. An aggregate label in that replay also pooled half-distance cases with half-amplitude starts. The [final tabulation](margin.json) separates them and reproduces every individual decision exactly. The tables here use the corrected groups.
