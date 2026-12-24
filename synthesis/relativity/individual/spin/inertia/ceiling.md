# Can uncertainty in the optical geometry rescue the central rate?

The [optical search](survey.md) returned no delayed fit to the central rate and no geometry satisfying the strongest material test. The next comparison uses the [earlier continuous ratio bound](protocol.md) to check these two negative results independently of the optimizer. This calculation was designed after the search.

## Absolute rate

For x and y the stellar masses and fixed period, the prompt zero-spin magnitude G is proportional to xy/(x+y)^(1/3). Its logarithmic derivative with respect to x is 1/x−1/[3(x+y)] > 0, and likewise for y. An upper bound thus comes from the high-mass corner (0.277, 0.53). Let Q bound the ratio of fastest delayed to slowest prompt magnitudes everywhere. The delayed magnitude at **any** permitted geometry and spin is bounded above by Q times the corner value of G. The two maxima may be at different places. The product is deliberately conservative.

Compare this bound to C and L. Report the signed distance from the observed central value and a sufficient fractional half-width assuming a future measurement retained that centre. Do not equate excluding C with failing the present [L,H] criterion. Use the existing upper-corner example with central radii and inclination as a positive control for the finite band. Keep the other law at the same geometry in every paired comparison.

## Strong companion test

Let β = x/[4(x+y)], A the complex sum of prompt and primary contributions, and W the printed companion weight at k₂ = 0.18. At zero spin feedback, the strongest test requires the whole disc of missing returns to pass. With printed signal Z and |Z| ≤ W the least magnitude in that disc is max(0, |A+β Z|−β(1−W)). Hence it is bounded **above** by

$$
\max\{0,\, |A|+\beta-2\beta(1-W)\}.
$$

The first two terms are at most the square root of the primary calculation's maximum-power envelope, because that envelope allowed all companion phases including alignment with A. For the subtracted term use the smallest β in the Brown rectangle. Square the result and multiply by the corner G. A value below L excludes a guarantee for every permitted completion, even without imposing the measured light curve. This test permits a free phase for missing weight. It cannot be used to reject a particular physical carbon/oxygen secondary.

Use exact archived integer bounds from the completed parent packet, recompute all velocity and mass assumptions of the high-mass example, and audit the completeness and signs of the optical returns. Keep solver nonconvergence distinct from loss of feasible states.
