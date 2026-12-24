# What moves four aperture differences across the tolerance?

22 December 2026 · Follow-up chosen after the [twelve-position test](offset-field.md). Preserve its score and all earlier reflection flags.

The complete profile missed four opposite-direction decisions on the finest original grid. At each field maximum the two individual errors reinforce one another. The result at indices 2 and 19 changes across meshes. The comparison below tests the local source of those discrepancies. It cannot establish the maximum over all times or the asymptotic law.

## What to test before looking

Write the two-component field as $S+E$, where $S$ is the unadjusted complex pulse predicted from the initial spectrum. Integrate the following identity over exactly the same moving window, dividing each term by 2.4.

$$
\lVert S+E\rVert^2 = \lVert S\rVert^2 + 2\,\mathrm{Re}\langle S,E\rangle + \lVert E\rVert^2.
$$

My prediction for each of the four pairs is that the maximum absolute difference will exceed 0.02 with the middle term retained and the last omitted. With only the middle term omitted I expect it to fall below 0.02. Report all four outcomes, including failures, at every resolution. These algebraic omissions measure contributions to an observable. The remainder includes any errors in position, phase and shape as well as radiation. A positive finding cannot identify the remainder with radiation alone.

## Scope

Use zero-based indices in the [frozen forecast](data/launch-forecast.json). The triples of faster input, slower input and offset index are (0,6,6), (1,12,3), (2,17,4), (2,19,3). Keep (0,3,0) and (0,3,9) as compatible and incompatible controls from the earlier schedule. Hold the receiver speed, offsets, reporting rule and window fixed. Read at half-unit intervals from 1600 through 2720, including every original sample in this interval. Retain the grid sized for 3200 after time 1600. Compare with the one-unit and original sixteen-unit subsets. Record signed terms at both maxima, the difference between numerical and analytic pulse integration, the closure error, and the original stored readings on overlapping grids.

Use spatial and temporal densities (6,12), (6,16), (8,16), (8,24) and (12,24). Split the old periodic endpoint between its two new locations with amplitude divided by the square root of two. At (8,16) repeat the original one-sided extension. For inputs 2 and 19 also evolve both channels independently with the split on the same grid. The other runs enforce reflection. Keep the original charge, tail and reflection thresholds. The signed columns in the [code](transient.py) give the recorded field, quadrature pulse, interference, squared remainder and analytic pulse in that order. The discrete peaks are lower bounds on the peak of any continuous interpolation through those values. Mesh differences provide sensitivity checks only.
