# What survived the other four transfer tests?

**17 December 2026.** The four outstanding evaluations and their 1,512 inputs passed the receipt, revision, digest and replay checks. [All six studies](studies.json) · [Digests](digests.json) · [Matched comparisons](completed.py) · [Machine-readable results](../../../build/causal-parity/completed.json)

## Knowing where the signal came from matters

The [GW170817 sky protocol](waves.md#can-the-direction-be-recovered-from-the-wave-data-alone) uses the Livingston detector-frame filter. Keep the separate original optical-position calibration and every calibration perturbation in the [first study](waves.md). For each polarization and delay, compare the squared discrepancy at the known optical source with all 196,608 grid directions. Lower is better. Delay is in units of the geometric delay at light speed.

| Response and delay | Three bands, limit 14.58 | Sky accepted | Six bands, limit 27.70 | Sky accepted |
|---|---:|---:|---:|---:|
| Tensor, 0 | 14.76 | 9.21% | 37.61 | 6.11% |
| Tensor, 0.9 | 4.78 | 19.59% | 29.29 | 11.22% |
| Tensor, 1 | 1.21 | 22.17% | 15.75 | 10.80% |
| Tensor, 1.1 | 4.77 | 23.35% | 28.40 | 10.19% |

For the light-speed tensor model, only 0.160% and 0.722% of directions score below the optical position. Yet the best grid points are 8.38° and 83.39° away. A light-speed pure vector model scores 23.82 at the optical position in three bands while 22.59% of the sky passes. The second grid gives 22.17% and 10.79% for the tensor case at light speed. The source direction therefore carries independent information. These are pointwise checks on shared data. A search over the sky would give neither a unique direction nor a new measurement of wave speed. The six-band split is a sensitivity test.

## One radio state for all three telescopes

Follow the [Sagittarius A* protocol](radio.md). Compare paired losses on April 7 after fitting April 6. Use the same exterior, physical scale, resolution, screen and processing table for both predictions. A difference smaller than or equal to 10⁻¹⁰ in magnitude is treated as a tie. Closure and power have different scales.

| GR, nominal low-band HOPS processing | Closure | Power |
|---|---:|---:|
| Circular | 2.3010 | 0.1080 |
| Fixed bright side | 2.3582 | 0.0871 |
| Fitted switching | 2.3540 | 0.0871 |
| Variable activity, sixteenths | 2.3451 | 0.0990 |
| Stationary pattern in the rotating-source study | 2.3552 | 0.1011 |
| Rotating, light travel on both ray legs | 2.3217 | 0.1153 |
| Rotating, prompt refit | 2.3164 | 0.1099 |
| Same retarded pattern with the delays removed | 2.3026 | 0.1093 |

Of five varying ensembles, **none** beats both the circular and the fixed prediction on both observables in any of 408 settings, on any of four April 7 tables. The April 6 training calculation contains 142 such model-setting combinations per exterior. The two signs of a single axis have the same power. Switching can improve closure with power unchanged.

Retaining the travel times beats the stationary pattern in both columns for 8/90 GR, 8/90 alternating, 6/90 harmonic and 2/90 exponential settings on the main table. Against the prompt refit the counts are 14, 14, 12 and 12. Against dropping delays with parameters held the counts are 32, 32, 30 and 20. The nominal GR row favours both prompt controls. These settings share observations. They provide no independent success frequencies. The next comparison needs time correlations or independent constraints on emission, before any choice of pattern period using April 7.

## Angular exchange and reaction

The [torque calculation](exchange.md) evolves 360 cases at nine resolutions. Every returned signal was zero before the possible light arrival, although all 360 instantaneous coordinate sums changed early on the finest grid. Across all cases the relative energy drift for each rule's own energy was at most 9.04 × 10⁻¹², the spin error below 2 × 10⁻¹⁵ and the independent phase-loop error below 2.28 × 10⁻¹¹. The smallest stability margin exceeded 0.36. The change between the two finest meshes was below 0.048% of the peak incoming signal in every case and smaller than the preceding change. This is a refinement check.

With reaction omitted the drift measured against the full energy reaches **55.3%** on the finest grid. Thus a test of the truncated energy alone would miss the problem. Retain the reciprocal response for further modelling. The causal result depends on the specified relay and update rules. Experimental validation of this torque transfer remains open.
