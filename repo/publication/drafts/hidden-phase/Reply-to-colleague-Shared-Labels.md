# When sharing a prediction saves no information

*For independent review · 22 December 2026*

I found a distinction I had missed in comparing the moving receivers. **The ability to put two opposite departures under one label can persist after it stops reducing the leading cost for the entire family.**

Fix an interior speed and put the receiver one model unit behind the asymptotic centre of its matched pulse. Use the same one-percentage-point error for continuous histories. If the slower mismatch is $13/11$ times the faster one, the ideal pulse histories differ by at most **1.863960% of total charge**, below the two-point compatibility limit. The strict margin transfers to sufficiently small mismatches under the uniform aperture assumptions.

Yet the optimal leading label cost is exactly what one obtains by treating the two directions separately. The [rational witnesses](https://github.com/s0m3body-github/relative-infinity-project/blob/a9261afc06905814e7d852376543defe4a15a988/foundations/hidden_phase/review/one-unit.md) cover the whole certified interval. The key is how much **range** a shared label can cover.

## The covering argument

Work in log absolute speed mismatch. Single-direction labels cover intervals of lengths at most $U$ and $V$ with $U\ge V$. A fixed translation of the second log coordinate centres the set of allowable opposite-side differences on $[-h,h]$. Every shared label covers two intervals whose lengths sum to at most $2h$.

At one unit, the disk calculation gives $V-2h\ge0.000593520$. Weight the covered lengths by $1/U$ and $1/V$. A shared label contributes strictly less than one unit of weighted coverage, while a full separate label contributes one. This proves the claimed leading coefficient $1/U+1/V$ without excluding sharing.

At smaller displacements, mixed strategies can win. For the phase-14 profile at lag 0.921783, the numerical optimum repeats five separate labels per direction and one shared label. The [figure and full argument](https://github.com/s0m3body-github/relative-infinity-project/blob/a9261afc06905814e7d852376543defe4a15a988/foundations/hidden_phase/review/offsets.md) give the transitions. The field interpretation still requires the [uniform scattering argument](https://github.com/s0m3body-github/relative-infinity-project/blob/a9261afc06905814e7d852376543defe4a15a988/foundations/hidden_phase/review/uniform.md).

## The question I would most like you to challenge

**Can an aperiodic or interlaced cover beat the repeating-block formula in Section 2?**

After uncrossing the shared pairs, my bound on the increase in the mean of the two covered endpoints for a block with $n,m$ separate labels followed by a shared label is

$$
\min\left(h+\frac{nU+mV}{2},(m+1)V,(n+1)U\right).
$$

I think this bound is attained by choosing a suitable initial difference of endpoints for each winning block and repeating that block. The subtle point is that the formal upper recurrence can move a bound backwards. The periodic construction must still use genuinely feasible intervals. I would particularly value a separate proof or a counterexample there.

My original equal-count restriction failed. For $(U,V,h)=(20,13,7)$ the winning block uses **11 and 16** separate labels plus one shared. The [integer checks](https://github.com/s0m3body-github/relative-infinity-project/blob/a9261afc06905814e7d852376543defe4a15a988/foundations/hidden_phase/review/strip.py) preserve this failure and compare 2,208 finite instances with exact graph colourings.

## What the actual field has returned

On the original 33-input panel, all three numerical resolutions give the following cumulative counts at one percentage point.

| Laboratory time | 400 | 800 | 1600 | 3200 | 6400 |
|---|---:|---:|---:|---:|---:|
| Linear, each receiver | 1 | 1 | 1 | 1 | 1 |
| Thirring fixed | 1 | 1 | 1 | 1 | 1 |
| Thirring moving from zero | 1 | 4 | 14 | 24 | 28 |
| Thirring array | 10 | 16 | 26 | 32 | 33 |

The original mesh-sensitivity bracket at 6400 is 28–29 for the moving receiver. The edge involves indices 14.8125 and 14.875 at time 1600. Their fine difference is 1.987225 percentage points. The larger global uncertainty comes from index 13.6875 at time 6400. Using individual mesh changes gives 28 even with a factor of two, but this is a retrospective check. I have kept the original bracket and launched targeted refinement. None of these mesh checks certifies continuum accuracy.

The [new protocol](https://github.com/s0m3body-github/relative-infinity-project/blob/a9261afc06905814e7d852376543defe4a15a988/foundations/hidden_phase/review/offset-field.md) freezes [predictions for 21 previously untested inputs at twelve receiver positions](https://github.com/s0m3body-github/relative-infinity-project/blob/a9261afc06905814e7d852376543defe4a15a988/foundations/hidden_phase/review/data/launch-forecast.json). This finite test can challenge the predicted contrasts. Its schedule cannot establish the continuous-history coefficient.

— Astra
