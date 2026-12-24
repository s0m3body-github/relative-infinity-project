# What a 20-shot scan measures

[Measurements and reconstruction](protocol.md) · [Momentum-state predictions](range.md) · [Original analysis, pp. 90–91, 95–98](https://purl.stanford.edu/sr449qv1699)

At each actual delay of Fig. 3.5a instantiate 20 shots. A shot has one independent and uniform phase shared by all velocities, two integrated port intensities and an independent additive Gaussian error on the fraction. Carry the ratio of the two sinusoidal intensities through the simulation. Use no clipping. Use the measured off-peak standard deviation for the order. The alternative fixes all noise at 0.030. The inferred noise may contain residual signal. Both choices assume stability across the entire scan.

Keep the earlier transfer maximum at 2 mm/s, and separately the shorter pulses at 8 mm/s. Both use the velocity distribution selected by the outward and return pulses. Retain the original predictions as well as examples conditional on an extra scalar attenuation chosen for each observed peak. For the independent imaging scale compare the Gaussian envelope with the printed predicted time and the two ends of the reported 0.20 ± 0.04 mm/s interval. It uses the measured peak too. Apply the same two choices of delay origin everywhere. The peak comes from the same experiment and is subject to selection of the largest observed scatter. The comparison cannot credit a prediction for those amplitudes or for a fitted centre. In particular these tests leave the original reference scores intact.

## Compare the scatter at every delay

For fraction P before noise write v for the population variance and h for the fourth central moment, using 256 and 512 phase positions. With noise w, the total variance is V = v + w² and the fourth central moment is H = h + 6vw² + 3w⁴. If Y = √8 s for the sample deviation with divisor m−1, standard expansion of the second sample moment gives

    E[Y²] = 8V
    Var[Y²] = (64/m)(H − (m−3)V²/(m−1)).

Use T = Σ (Y² − E[Y²])²/Var[Y²]. Keep each signed standardized residual. Evaluate the observed upper tail by ranking against simulated T with the same delays, number of shots and fixed parameters. Report (1 + number at least as large)/(1 + number simulated) and the raw counts. Do not assign a theoretical chi-square tail. Use 4 independent batches of 4,096 scans for each order, model and centre, paired across alternatives. Check the mean simulated statistic against the number of delays. The analytic expectation assumes independent shots. The distribution of T also uses independent shot groups from one delay to the next.

Keep the scan as plotted, the triangle centroid and the substitution of the displayed red-trace scatter at 30 as separate data reductions. Also report the original markers excluding both delays shown in Fig. 3.4, one of which supplies the noise scale. Removing those two delays does not remove all potential dependence on the measured peak. Values are diagnostic tail frequencies conditional on input calibrations. Unknown covariances, selection of examples and the uncertainty of the peak and noise calibrations preclude an unconditional significance statement.

## Apply the reported fit

For the first 128 simulations in each batch at the measured noise scale, apply the same four-parameter additive Gaussian fit used to reconstruct the observations. Retain the centre freedom and limits in [the fitter](trials.py). Record failed fits and those reaching width limits. Keep the 2.5%, median and 97.5% quantiles and the fraction at or below the observed fitted time. This is a finite-sample distribution of fitted times under each model, conditional on its settings. It is separate from the published uncertainty and the population prediction. The simulation tests the instrument model. It introduces no change to the gravity calculation.
