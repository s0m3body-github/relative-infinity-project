# What would count as an advance prediction?

**Status on 20 December 2026.** This is a proposed test design. No outside custodian, sealed observation or preregistered new measurement is claimed. The [new calculation](../../../gravity/orbits/clock_case/README.md) used known data. Freezing a grid before a rerun protects against changing the grid mid-analysis. It cannot turn a published result into an unseen one.

## A quantitative target for an outside group

Take the dimensionless critical impact parameter of a static spherical source, normalized using a mass measured independently of the shadow. In an angular measurement use angular diameter $\theta$ in radians and source distance $D$ to form

$$
\delta=\frac{\theta D c^2}{6\sqrt3\,GM}-1.
$$

Under the [stated exterior assumptions](../../../gravity/orbits/clock_case/math.md), Schwarzschild gives zero. The reciprocal ruler with one supply-to-work transfer gives $(11+5\sqrt5)/(12\sqrt3)-1$. Arbitrarily many additive stages cannot go below $2e/(3\sqrt3)-1$, about **+4.63%**. The harmonic ruler with one transfer also gives zero. The alternatives must be chosen in advance. Switching rulers after the reading would change the prediction.

An outside team could withhold a **separate** image reduction and its mass-to-distance calibration. First establish that spin, viewing angle, source variability, emission model, external lensing and instrument calibration can be bounded for all candidates. Fix the reconstruction and mass procedure without access to the target. An emission calibration that presupposes the reference metric needs a demonstrated transfer bound. If these conditions cannot be met, the comparison remains conditional. The existing Galactic Centre intervals are too broad to separate the two limits reliably.

For a proposed comparison, use a single two-sided 95% confidence set for $\delta$ with coverage checked on withheld simulations under both laws. Propagate calibration covariance and enlarge the set by independently justified systematic and numerical bounds. Aim for total width below 0.0462. Publish the entire set, including disconnected parts. Before unsealing, specify one primary target and one reduction. Do not select among pipelines on the result.

| Outcome | Decision for this test |
| --- | --- |
| The set contains zero and lies entirely below the reciprocal lower bound | Reject the stated reciprocal family. Retain Schwarzschild and the coincident harmonic control. |
| It excludes zero and contains the preselected reciprocal prediction | Reject the static Schwarzschild value under these assumptions. Investigate the reciprocal law and its alternatives. |
| It excludes both fixed predictions | Both fixed versions miss. For a family claim also compare the full allowed family. |
| It includes both, or coverage and calibration fail | No selection. Report the limiting uncertainty. |

A bound on a family is only a necessary condition. A point above its floor need not be attainable. Any claimed difference from established physics would also need the best applicable conventional calculation, including spin where relevant. A new measurement cannot by itself establish the mechanism behind a matching value.

## Record to close before revealing a target

1. **People and access.** Name the investigator and independent custodian, record time in UTC, summarize prior access and say whether the data already exist. Obtain permission to identify contributors.
2. **Question and domain.** State the physical law, signed observable, units, validity conditions and what outcome would retire the law. Specify the strongest conventional comparator and all adverse controls.
3. **Frozen inputs.** Publish the code revision, environment, input digests, calibration subset, fitting bounds and fixed parameters. The custodian records an immutable identifier for the hidden target and keeps its values separate.
4. **Prediction.** Deposit both numerical forecasts, covariance model, corrections, sensitivity cases, exclusion rules and decision table in a dated read-only record. Agree on sample size and stop conditions before access.
5. **Reveal.** Release inputs where permitted. Run the fixed code, keep all residuals and failures and distinguish exploratory repairs from original predictions. Request an independent implementation and archive discrepancies.

A target acquired after registration can test a forecast before observation. An older result held by a third party can test a blinded reanalysis. A public result already inspected by the authors supports retrospective tests. [Preregistration guidance](https://www.cos.io/initiatives/prereg)

## The broader hypothesis

If both local rates are $R_i=s(t)h_i$, their simultaneous ratio is $h_1/h_2$. A common rate can exist in an objective account even though the ratio cannot identify it. A decisive test of finite local capacity needs a derived channel-dependent consequence or a second observable that cannot absorb the change into the same clock convention. We do not yet have a general prediction of that kind.
