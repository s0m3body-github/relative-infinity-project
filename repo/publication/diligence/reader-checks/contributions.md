# Contributions and checks

**Martin Hajduch founded Relative Infinity and remains the principal source of its scientific ideas.** He frames the physical questions, proposes mechanisms and designs tests that can challenge them. His questions include how to distinguish a physical event from its observation, how clocks compare local changes and how a probe affects what it measures. The [Relative Infinity Project](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/CITATION.cff) also receives collective credit for this software edition. Citation of the software does not confer authorship of the underlying measurements or algorithms.

**AI assistance was extensive.** OpenAI Codex assisted with literature searches, mathematics, alternative hypotheses, experiment design, implementation, automated runs, analysis, technical editing and preparation of this edition. The project also uses AI-generated illustrations. The numerical figure for the [clock study](../../clock_case/README.md) represents stated formulas and published intervals. Narrative illustrations are explanatory. No reliable percentage of the intellectual work can be assigned from the record.

The founder set the objective and requested the review and publication. This record makes no claim of line-by-line human verification, outside peer review or independent replication of the physical proposal. Errors in assumptions or shared code can survive all the tests below.

| Claim | What the project has checked | What a fresh review should do |
| --- | --- | --- |
| [Station drift](../../clock_case/math.md) | Match every reduced time to JPL, reconstruct signed metres from stored predictions, cancel polynomial delays exactly on selected dates. | Generate the trajectories and both radio legs independently. Investigate calibration discontinuities. |
| [Clock and critical ray](../../clock_case/math.md) | Derive the bound, compare analytic limits and numerical minima, hold the clock fixed while changing the ruler. | Challenge the physical origin of the ruler, the exterior assumptions and the conversion from image to ray. |
| [One orbit, two signals](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/gravity/orbits/s2_redshift/README.md) | Refit early observations, vary numerical precision, retain a flagged-epoch sensitivity and recalculate scores from simulated errors. | Implement a separate integrator and an independently calibrated image and spectral reduction. |
| [Two detectors](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/quantum/particle_love/methods.md) | Reimplement the replay with new random directions and repeat the six fitted comparisons. | Reconstruct the ion observations and their covariance. Explain how a shared selector could be implemented physically. |
| [Historical record](README.md) | Match all case identifiers and verdicts in both preparations. Retain the original failures. | Audit the comparator, dependencies and independent calibration of each claimed advantage. |

## How to challenge a result

Choose one claim. Save a dated implementation and its input choices before looking at our code or numerical output. For a concise example use the [four-visit station test](../../clock_case/math.md). Read the reduced tracking times independently, preserve station pairing, and record exactly which dates you used. Report both signs and the lower bounds, including any disagreement. An agreement on stored forecasts tests the algebra and transcription only.

[Open a public issue](https://github.com/s0m3body-github/relative-infinity-project/issues/new) with the tag, method, data source, environment, commands, signed discrepancy, uncertainty and any prior access to the results. Say whether this was a replay, a new implementation, a new reduction of the data or a new measurement. Cite the original data providers as well as the edition. Corrections should carry the old claim, the first divergent step, a regression test and a dated successor.
