# Correct the interpolation without changing a field history

The [original reduction](cadence-original.json) failed the pre-existing cubic test. The test data are $64(x-60)^3$ at the integers, with target −27000 at 52.5. The program gave −440. The [first implementation](https://github.com/s0m3body-github/relative-infinity-project/blob/44344aae8f5ed7d9305706061a154b1799c0068f/foundations/present/launch/link/cadence_study.py#L46-L59) used $x-a$ in every factor of the weight of node $a$. The formula is

$$
w_a(x)=\prod_{b\ne a}\frac{x-b}{a-b}.
$$

The omitted index changes both the linear and the cubic scores. Discard all original classifications as evidence about the [registered test](cadence-plan.md). Preserve their values and failing assertion. The 122 physical records and comparison with earlier full turns precede interpolation.

Repair the shared interpolation function, keeping the knots, node selection, rounding, readouts, test spacings, distance rule and decision criteria fixed. Use rational weights and exact rounding to nearest with ties to even. Run the existing tests. Check every interpolated intensity by a second expression in forward differences on each node block. Recompute the decisions from the same five and seventeen readings with no solver rerun except the fixture in the test. Compare the full set of decisions to a separate nearest-distance calculation. The repaired score must still face the 60/64 prediction and the separate strict improvement requirement.
