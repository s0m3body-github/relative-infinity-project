# Hajduch’s thesis · Five questions for a scientific review

[Check the evidence](README.md) · [Contributions and AI use](contributions.md) · [A proposed outside test](prediction.md)

**Can a single rule for local physical change predict both what happens and what different instruments record?** This is the question behind Hajduch’s thesis. We start by asking whether a proposed rule can recover results already explained by established physics. Our first milestone is experimental parity with general and special relativity using one consistent model. We have yet to reach it.

A useful test can remove an explanation even when it cannot identify the correct one. In the [S2 study](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/gravity/orbits/s2_redshift/README.md), we fit the star’s early orbit and use one trajectory per model to predict both its later sky positions and its spectrum. Removing the spectral effects of gravity and motion leaves an acceptable position fit. The spectral error rises from about 89 to 194 km/s. The three complete models pass the primary comparison together and fail together when a flagged position is restored with correlated errors. The experiment is sensitive to what the clock contributes. It cannot choose among those three accounts of gravity.

## 1. Which equations generate all the studies?

We have no single closed set of equations that generates them all. The studies compare competing rules. For each one we need to specify which state changes, what is exchanged, how an instrument interacts with it, and how the instrument forms its record. The distinction between physical history and measurement by itself leaves many different physical laws possible.

In the [clock study](../../../gravity/orbits/clock_case/math.md) we can follow one branch from local work counts to a rate, a motion law and an instrument reading. The algebra of the count fixes the stationary rate conditional on the load. We separately assume the source law, the spatial scale, the metric motion of matter and the optical response. Changing just the spatial scale lets the same clock give a different shadow. We still need a physical derivation that selects the scale.

In [Particle Love](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/quantum/particle_love/methods.md) the two detectors have the same two initial directions. One end can select a direction for both. In that branch the cosine follows from the [choice protocol of Degorre, Laplante and Roland](https://arxiv.org/pdf/quant-ph/0507120#page=5). Our questions concern what changes in the simulated record when we swap the selector and how often the protocol must be used under one specified alternative. We have no physical derivation of the shared selection for spacelike measurements. A bit suffices in this simulation. That does not establish that nature transmits a bit.

## 2. Which experiment most strongly favours this thesis?

We have yet to establish a robust advantage over the best applicable conventional calculation. The [261 comparisons](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/simulator/measurement-results.md) record individual decisions under each case’s stated rule. A row can reuse a measurement or test another candidate on the same measurement. The priority is to explain the cases where the reference succeeds and a proposed rule fails.

Among 132 joint passes, 39 have coincident recorded predictions. Including those 39, 70 differ by less than 0.0001% of the RMS measured value. That percentage says little about detectability until compared with the experimental uncertainty. The original cases stay visible even when another version succeeds on the same measurement.

For a concrete example, inspect the [140° hydrogen test](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/repo/publication/2026-12-10-hydrogen-at-140.md). In the reported candidate set, 59 variants survived calibration. Every one predicted a ratio below 0.6 where the experiment gave 2.17 ± 0.25 and the published reference gave 2.10. A fit that uses the missing angle can improve agreement. Only a separate test can tell us whether that improvement transfers.

## 3. What have you predicted before a measurement?

For a static spherical source with the specified interior, [the reciprocal family](../../../gravity/orbits/clock_case/README.md) requires a shadow at least about 4.63% larger than the Schwarzschild value at the same mass and distance. We knew the published observations when we formulated this comparison. The [proposed external test](prediction.md) explains what would have to be fixed before observing a new target.

One [conditional forecast](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/README.md) compares two shapes of a light pulse. The predicted change in the return time of a separate clock signal is positive, +0.02753343 GE/c⁵, where E is delivered to each outer mass. This assumes a specified geometry, heat retention and recoil model. Linearized GR shares the forecast under the same assumptions. The timing effect is extremely small. The optical energy and heating assumptions are more accessible to measurement.

We have also [frozen a hydrogen rule before scoring it](https://github.com/s0m3body-github/relative-infinity-project/blob/36c2c6bdb8db82746bcdbd981b5399e9ae87c615/repo/publication/2026-12-08-hydrogen-mixture.md#the-independent-michigan-test) on another published experiment and [reported its failure at 36°](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/repo/publication/2026-12-09-michigan-hydrogen.md). Those data were already public. An advance prediction that distinguishes the theory on genuinely unseen observations remains a goal.

## 4. What would make you abandon the idea?

We can reject specific laws. On 220 later Mercury ranges, the original linear clock model with its specified free-fall law missed by about 8.52 km RMS. The GR reference missed by 1.99 m. A successor agreed with GR on these shared inputs. Both original rows remain in the [data file](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/simulator/measurement-results.csv) as `mercury-linear-clock` and `mercury-range`.

A limit on local change is still too broad a proposal for a single decisive test. If every local process slows by exactly the same fraction, comparing two local clocks cancels that fraction. The next step is to identify a measurable consequence that every allowed version of a specified rule must share, with a rejection criterion fixed in advance. We cannot yet point to such a test for the full proposal.

## 5. Who did the work and who checked it?

Martin Hajduch founded Relative Infinity, remains its principal source of research ideas and sets the scientific priorities. AI assistance has been substantial, including literature searches, mathematical development, programming, experiment design, analysis, writing and illustration. We cannot reliably assign a percentage to those contributions. Our automated checks can detect a changed result, including a failure that disappears unexpectedly. Repeating a calculation inside the same project does not establish that its assumptions are correct.

The [second calculation](README.md) reproduces the original counts, the S2 scores and all six trapped-ion fits. It also checks the selector result with new random directions. These are internal checks. [Responsibilities and remaining checks](contributions.md)

For an outside check, we invite a fresh implementation of the [two-detector replay](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/quantum/particle_love/methods.md#the-paired-replay). Before inspecting our implementation, use normalized random three-dimensional vectors and place the detector axes 45° apart. Hold each pair of candidates fixed while exchanging the selector. Report the two mean sign products, the fraction of trials where either sign changes and the uncertainty of their paired difference. Record the seed, conventions and code revision. [Compare your result with the published record](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20/quantum/particle_love/results.json) and [report agreements or discrepancies](https://github.com/s0m3body-github/relative-infinity-project/issues/new).

That would check a specific calculation. Establishing a physical mechanism or a unified theory requires further evidence.
