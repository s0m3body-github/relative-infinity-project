# Restore the failed long rings without changing the model

The [initial run](common_probe_results.json) lost 18 inputs at length 1536. The original Neumann representation integrates two hyperbolic functions to opposite ends of the ring. At large inverse range times length, tiny interpolation errors in a distant tail are multiplied by growing hyperbolic weights. Check the actual discretization against a constant source and a cosine with known analytic solution.

Use the same nodes, integration matrix I, stationary residual, load, velocity, probe and matter branch. Instead solve the integrated Neumann problem \(h-h(0)=I^2(\mu^2 h+f)\) with \(W(\mu^2 h+f)=0\) in the redundant first row, then use \(h'=I(\mu^2 h+f)\). The comparison includes 384 and 768 as overlaps. Replace only the explicitly failed branches in the aggregate checks and keep both algorithms' results.

For the signed momentum a finite last velocity step leaves a common extrapolation error even on the unit-speed branch. Report it and the exact pressure prediction separately. The controls include all compositions at 768 and retain the old successes and losses. The stationary 128× forecast remains on the original grids.
