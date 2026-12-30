# Reproduce the control and learning comparisons

[Study](README.md) · [Assumptions and resources](inventory.json) · [Earlier controls](../finite/replay.md)

Use Bash at the repository root with Python 3.10 or later. These experiments use the standard library and require no network access.

~~~sh
module=foundations.agency.aspect.sequence
python3 -S -m unittest "$module".ordering.test_{orbit,degree,probe,mix,window,learn} "$module".finite.test_{cut,noise,blind}
python3 -S -m "$module.ordering.verify"
~~~

The distributed replay ran **37 tests** and **287 comparisons** including the 43 earlier controls. The portable [checker](verify.py) uses the same calculations. Give it one or more table names such as `window learn` to restrict the expensive replays. The final summaries, [direct probe check](audit.py) and [figure](figure.py) still use the full archives.

| Question fixed before its run | Implementation | Results |
|---|---|---|
| [Preserve the histogram and pairs](orbit-plan.md) | [orbit](orbit.py) | [66 layers](orbit.json) |
| [Bound the order needed](degree-plan.md) | [degree](degree.py) | [35 parameter pairs](degree.json) |
| [Try independent requests](probe-plan.md) | [probe](probe.py) | [56 designs](probe.json) |
| [Optimize request counts](mix-plan.md) | [mix](mix.py) | [14 games](mix.json) |
| [Separate detection from control](window-plan.md) | [window](window.py) | [31 window sizes](window.json) |
| [Learn in one life](learn-plan.md) | [learn](learn.py) | [42 training schedules](learn.json) |
| [Replay independent faults](../finite/noise-plan.md) | [noise](../finite/noise.py) | [18 comparisons](../finite/noise.json) |
| [Replay the first counterexample](../finite/blind-plan.md) | [blind](../finite/blind.py) | [25 comparisons](../finite/blind.json) |

These were sequential investigations. We chose the later questions after reading earlier results. The fixed 13, fixed 14 and fair mixture calculations in [audit.json](audit.json) are follow-up controls at the same slope as the optimized mixture.

## Cross-checks and precision

* Compare the permutation argument with direct pair counts and intersections of incidence columns for every legal starting pattern. Check short tails by enumerating deliveries. Check the opportunity bound against every depth-four binary tree. The first calibration sensitivity run failed on seven slices. The [derivation](degree.md) records the correction. The test for increasing tolerance stays in the suite.
* Compare the supporting line with a separate backward evaluation and exhaustive short trees. For the optimized mixture, recompute the lower bound without the optimizer. Check the upper witness against every request count. The shorter games with a passive ceiling can be infeasible, since the probability of no opportunity alone gives an active ceiling $1-(1-p_0)(3/4)^n$.
* For the window, count either attempted positions in the set or delivered discrepancies in it. Enumerate short masks directly. All these branches use integer or rational arithmetic to decide inequalities. Decimal fields are summaries.
* During learning propagate a saturating confirmation count, moving integer mass on a grid of $2^{144}$ units. Flooring each of at most $h$ transfers per epoch adds at most $h/2^{144}$ total variation. Compare with the binomial expression at 70 decimal digits. The error propagated into the final event is bounded by $32hd/2^{144}$ before float display, by coupling the 32 marks. Test the short cases by retaining the actual type in a separate recursion and summing all final flags on small bodies. [Tests](test_learn.py)

The checks test calculations against other implementations and the stated assumptions. They provide no independent human review, measurement of physical energy costs or evidence about native randomness.
