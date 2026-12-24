# Two checks after the sampling study

[Sampling protocol](sampling.md) · [First reduction including failures](sampling_results.json)

## Starting values

Some simulated 20-shot samples have √8 s > 1.05. The previous optimizer uses √8 s at the highest marker minus 0.05 to initialize the amplitude. Its parameter box admits amplitudes only through one. Keep the data and that box intact. Project only the starting point into the box. Reproduce the same draws by batch, confirm every failure index from the excess starting amplitude, check a retained fit in each affected batch, and refit only the failed scans. Reuse all other fits. Confirm that none of the variance scores changed. Report how many restored fits hit the amplitude limit. The earlier conditional runs had complete fits.

## Are the distant markers compatible with a single noise scale?

The largest variance residual in the 60-recoil comparison is in the wings. Inspect this after the fact. Take |δT| ≥ 70 µs at 30 and 60, and the two isolated points at −50 and +75 µs at 90. For k independent sets of 20 Gaussian errors of the same variance, the ratio R of the largest sample variance to the smallest has a distribution independent of noise scale. Integrate over which draw of 19-degree chi-square is smallest. With density f and survival function S the upper tail is

    k ∫ f(x) [S(x)^(k−1) − (S(x) − S(Rx))^(k−1)] dx.

This covers the choice of extreme pair within that set. It does not account for choosing this check, the order or the wing cut after looking. The diagnostic pooled noise scale assumes no remaining signal. A common mean across delays is unnecessary. The same calculation with two points must agree with the two-sided F tail.

Allow an additional fringe with a phase-dependent denominator. Each noiseless fraction differs from d by at most r = |z−dg|/(1−|g|). Conditional on all phases and a common independent Gaussian noise scale w, the sum of the noncentralities of the variance draws is at most 20 Σ r²/w², since centering cannot increase a norm. Use w ≥ 0.020 as an explicit sensitivity assumption. A noncentral chi-square is a mixture over the central degrees of freedom plus twice a Poisson variable of mean half the noncentrality. The chance of no additional degrees anywhere is at least exp(−10 Σ r²/w²). Count every other outcome as exceeding the observed ratio. Apply this bound separately to all 14 fixed responses per order. A bound near one carries little information. No assumption of equal noise across orders enters this test.
