# Which agreements survive ordinary preparation and feedback?

24 December 2026 · [Research draft](extended_clocks.md) · [Frozen predictions](extended_forecast.md) · [Job records and collection](runs.md#extended-clock-experiments)

## 1. Launch the disturbance outside the clock

A compact log-mass packet can be prepared as two freely translating channels. The map is initially the identity on the interval \(|x|\le d\). Only the exponentially small clock tails differ from the transformed solution when d is large. The [experiment](incoming_clock.md) deliberately releases ordinary stationary clocks. The channels have prescribed initial data and transport themselves at matter speed. This is a separate matter-sector control. The reciprocal massive scalar was absent.

| Initial undisturbed radius d | Ordinary versus transformed initial norm difference | Maximum difference between their B-minus-A rate traces at 96 cells |
|---:|---:|---:|
| 0 | 1.38 × 10⁻³ | 214.38 ppm |
| 4 | 1.45 × 10⁻⁴ | 13.42 ppm |
| 12 | 1.58 × 10⁻⁶ | 0.0979 ppm |
| 24 | 1.80 × 10⁻⁹ | 0.0000753 ppm |

The last column compares the two preparations on an identical grid. The raw discrepancy between the two clock types is larger. At d = 24 it falls from 4.49 ppm at 96 cells to 1.12 ppm at 192. At 192 cells the exact preparation gives 1.12 ppm and the silent preparation 0.64 ppm. The common modulation reaches +22.13%. Successive extrapolations differ by more than the remaining estimate. The two launches are indistinguishable at the achieved absolute precision. This is an existence example with ordinary initial matter and a causal incident disturbance.

For a separate periodic wave at a common measurement crest the extrapolated peak discrepancy is 6.27% after an abrupt ordinary launch. A smooth amplitude ramp lasting 16, 64 or 128 time units leaves about 16,608, 3,944 or 207 ppm respectively. Starting freely translating standing-wave channels at a previous zero of the mass disturbance leaves about 9,567, 4,675 or 3,323 ppm for prehistories of 16, 80 or 144 time units. The initial local mass value alone does not determine the subsequent clock state. These finite windows provide no general relaxation theorem. [All trace comparisons](incoming_clock_results.json)

The first version failed compilation because the compiled trace allocation used an unsupported complex type. The corrected version specifies complex128, returned all 109 trajectories and passed four tests. The [failed record](incoming_first_error.json) and [assignments](incoming_first_assignments.csv) are retained.

## 2. Equal-K clocks and nonlinear memory

The original pulse study used an additive mass drive. The [new pulse comparison](pair_memory.md) uses \(m=e^{Bf(t/T)}\) and equal \(\int_0^1(f')^2du=13\pi^2/4\) for four shapes. The sign here is **A minus B**. For homogeneous mass the local approximation gives
\[
 \Phi_{A-B}\simeq \Delta K\int e^{-\sigma}\ddot\sigma\,dt
   = \Delta K\int e^{-\sigma}\dot\sigma^2\,dt
\]
when the endpoint derivatives vanish. Its sign-even leading term is positive for the original pair and proportional to \(B^2/T\). Halving amplitude therefore reduces it fourfold. The conditional prediction for the exactly matched pair removes this term. The next local correction may scale as \(B^2/T^3\).

For each trajectory the observable is the accumulated phase divided by its own initial angular frequency. Compare the quadratic contribution at B = 0.001 averaged 256 to 512 units after switch-off. The wave shapes are \(\sin^{2p}(\pi u)\cos(2(p+1)\pi u)\) for p = 1, 3 and 4, rescaled to the common integral. The single hump is a rescaled \(\sin^2(\pi u)\). At duration 2048 the original-pair derivative prediction is +7.415 × 10⁻⁹ for every shape.

| Shape | Original pair, T = 2048 | Matched pair, T = 2048 | Matched mean at 1024 divided by mean at 2048 | Matched mean change from 12 to 16 sites |
|---|---:|---:|---:|---:|
| p = 1 | +7.536 × 10⁻⁹ | +1.373 × 10⁻¹⁰ | 8.28 | 1.23 × 10⁻¹⁰ |
| p = 3 | +7.840 × 10⁻⁹ | +4.864 × 10⁻¹⁰ | 8.29 | 3.18 × 10⁻¹¹ |
| p = 4 | +8.061 × 10⁻⁹ | +7.398 × 10⁻¹⁰ | 8.42 | 2.05 × 10⁻¹¹ |
| Single hump | +7.724 × 10⁻⁹ | +1.964 × 10⁻¹⁰ | 1.15 | 1.67 × 10⁻⁹ |

The two smoother zero-area pulses give the clearest evidence for the proposed inverse cube. Their late ranges are below \(10^{-13}\). At duration 2048 the doubled-filter changes on 12 points are \(3.24\times10^{-11}\) and \(2.09\times10^{-11}\), respectively. The p = 1 ratio has a large discretization uncertainty. The single hump still rings through a span of \(3.12\times10^{-8}\), and its mean is unresolved. The four original-pair means remain distinguishable at finite duration. Equal leading derivative integrals do not make histories identical.

The complete nonlinear p = 3 and 4 matched runs give full- to half-amplitude ratios of 3.99997 and 3.99999 at 2048. The initial regression compared two phases in different amplitude units. Its old combination \(4F(B/2)-F(B)\) removes the leading quadratic signal. The corrected quadratic extrapolation in full-amplitude units is \([16F(B/2)-F(B)]/3\). The [original failure](pair_memory_first_check.json) is preserved. The [recheck](memory_check_results.json) repeated all comparisons on the same [132 inputs](pair_memory_results.json), verified unchanged outputs and passed four tests.

The [finer duration sweep](memory_limit.md) checks 20 and 24 sites per unit, extends the drive to 4096, and tests whether dividing the next term by the integral of the squared second derivative makes the two smoother shapes agree. These tests are separate from the [additive pulse and ring study](replay_findings.md#isolating-the-small-quadratic-response).

The [completed comparison](scale_findings.md#6-closed-pulse-shapes) gives matched suppression factors of 8.068 and 8.101 on the smoother shapes. After normalization the values approach each other. The positive-area hump remains sensitive to ringing.

## 3. Which part of the clock response comes from the scalar?

At the mechanical speed \(c_s^2=1/2\) take the earlier inferred load \(\lambda=0.003741800\), incident wave at the crossing and length 384. The [controlled decomposition](clock_gap.md) uses the same incident mass amplitude through three linear solves. The in-phase response is B minus A.

| Contribution | Fractional response per unit incident amplitude |
|---|---:|
| Bare clocks | +1.74 × 10⁻¹⁶ |
| Change from stationary dressing | +9.02804 × 10⁻⁷ |
| Additional response from the induced outgoing field | +1.09581 × 10⁻⁶ |
| Total | +1.99861 × 10⁻⁶ |

The quadrature is −1.14 × 10⁻¹². The change with spectral order is \(1.15\times10^{-15}\). Both the equilibrium self-field and the response of the surrounding field are needed to reproduce this measurement.

### Three ways to approach a large scalar range

In the static field equation \((-\partial_x^2+\mu^2)h=-\lambda\mu^2\rho\), let \(\mu=(\pi/96)/d\). Reduce the gap, wavenumber and frequency together, increasing the ring length by d. Keep the incident wave on the matter crossing. The first preparation is shared. At d = 32 different laws for the interaction strength give very different answers.

| Quantity held fixed | Response at 8 | Response at 16 | Response at 32 | Central h at 32 |
|---|---:|---:|---:|---:|
| Dimensionless load \(\lambda\) | +2.923 × 10⁻⁸ | +7.203 × 10⁻⁹ | +1.787 × 10⁻⁹ | −0.0000101 |
| Line Green coefficient \(\lambda\mu/2\) | +2.342 × 10⁻⁷ | +1.154 × 10⁻⁷ | +5.724 × 10⁻⁸ | −0.000322 |
| Source coefficient \(\lambda\mu^2\) | +1.892 × 10⁻⁶ | +1.880 × 10⁻⁶ | +1.895 × 10⁻⁶ | −0.010303 |

At fixed load the common crossing response falls about fourfold on the last doubling. At half and twice the crossing wavenumber the corresponding factors are both close to four. The matched pair at the crossing still differs by \(+2.49\times10^{-8}\) at d = 32 for this load. Bare equal-K matching does not remove dressing. Holding the Green coefficient fixed reduces the original discrepancy about twofold instead. In the fixed-source case the central disturbance grows. This sequence does not demonstrate a nonzero limiting discrepancy on a fixed weak background.

One reason to expect different behavior is that the isolated static Green kernel contains \(-\lambda\mu e^{-\mu|x-y|}/2\). Its constant term acts nearly equally across a localized clock. The next term is proportional to \(\lambda\mu^2|x-y|\). This observation motivates the three paths. A uniform dynamical error bound, particularly with a growing central shift, remains open. [Both compositions, loads, frequencies, complex responses and order checks](clock_gap_results.json)

### Separation changes even a static comparison

Place the two clocks either together or at opposite reflection centres on a ring. For a uniform static incident offset the original pair on length 384 has a shared difference consistent with zero at the inferred setting. At opposite centres the difference is +4.7666 × 10⁻⁵. The spatial separation contrasts at distances 96, 192 and 384 are +4.4098, +4.7666 and +4.7834 in units of \(10^{-5}\). With a driven cosine at frequency 0.01 and spatial wavenumber \(\pi/48\), the corresponding contrasts are +4.3341, +4.7113 and +4.7291 in the same units. The two sites see the same external spatial phase. In this experiment the induced field is periodic and the clock centres are held by symmetry. It measures a frequency response, without extracting an acceleration or a travel time.

**Scope.** The calculations establish examples of clock agreement and disagreement under explicit protocols in a one-dimensional model. A finite size correction can coexist with a common local time standard. A proof for arbitrary compositions in a single interacting law, independent gravitational calibrations and GR/SR parity all remain open.
