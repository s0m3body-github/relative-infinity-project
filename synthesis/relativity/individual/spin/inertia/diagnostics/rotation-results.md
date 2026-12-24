# J0651 · How the optical spin changes the clock test

22 December 2026 · [Protocol](surface.md) · [Held results](surface.json) · [Optical fits](matched.md) · [Recovery experiment](inject.md) · [Scheduler record](../../../../../../repo/continuity/individual-parity.md#j0651-surface-rotation-and-speed-recovery)

**The nominal seven-pixel Brown result is sensitive to the assumed stellar rotation.** Giving the optical surfaces the same 95% spin as the clock removes the earlier agreement for both GR and rotating storage. This concerns the tighter, preliminary J0651 comparison. Neither stellar spin was measured. Keep the original registered results.

## A direct check at fixed geometry

The 80 held-orbit jobs and their comparison finished. For each of four disjoint sets of orbits, the test compares two previously selected speeds on the same held exposures. One speed came from the optical fit and the other used the eclipse clock under rotating storage. The table gives the latter minus the former in summed squared residuals divided by the individual variances. Positive values mean that the clock-selected speed predicts the brightness less accurately. The nonlinear geometry is fixed here. The linear nuisance coefficients are fitted on training exposures for each trial.

| Primary spin | Companion spin | Five pixels | Seven pixels |
|---:|---:|---:|---:|
| 100% | 100% | +24.74 | +8.29 |
| 95% | 100% | +27.25 | +8.86 |
| 100% | 95% | +24.73 | +8.29 |
| 95% | 95% | +27.25 | +8.86 |
| 99% | 99% | +25.26 | +8.41 |
| 90% | 90% | +29.57 | +9.39 |

These are nominal Roche shapes with circular delay. Changing both surfaces from 100% to 95% increases the penalty by +2.51 at five pixels and +0.57 at seven. The primary accounts for nearly all the change. The central 95% of 10,000 paired whole-orbit resamples within night gives +1.82 to +3.25 and +0.21 to +0.93 for those changes. The seven-pixel **penalty itself** still spans zero (−0.42 to +18.69). These are descriptive ranges conditional on the fitted curves. The apertures share exposures.

At five pixels the mean changes in the twice-orbital brightness cosine from slowing both surfaces are +0.000122 in g and +0.000117 in r. The corresponding changes from imposing the timing speed at synchronous spin are +0.002006 and +0.001913. The surface change acts in the same direction. The [earlier refit](next.md) shows why the fixed-geometry penalty alone cannot exclude a speed.

## First full optical fits

The table uses the nominal 690 accepted Gemini frames, both stellar constraints in turn and the circular eclipse delay. Each job saves the optical solution before reading the period derivative. The timing spin is held at 95% in **every** row, using the separate 95% evaluation for synchronous optical fits. Predictions have units of 10⁻¹² s/s. The preliminary target is −9.090 ± 0.023 with two reported errors allowed.

| Aperture | Stellar constraints | Optical spin | Companion km/s | GR | Rotating storage | Fixed storage |
|---|---|---:|---:|---:|---:|---:|
| Five | Brown | 100% | 312.57 | −8.034 | −8.032 | −7.549 |
| Five | Brown | 95% | 311.34 | −7.971 | −7.970 | −7.488 |
| Seven | Brown | 100% | 331.56 | −9.098 | −9.097 | −8.548 |
| Seven | Brown | 95% | 330.24 | −9.025 | −9.024 | −8.477 |
| Seven | Updated spectroscopy | 100% | 323.55 | −8.634 | −8.633 | −8.113 |
| Seven | Updated spectroscopy | 95% | 322.69 | −8.590 | −8.588 | −8.069 |

The five-pixel updated fits also miss under all three laws. At seven pixels with Brown inputs, the GR and rotating residuals change from −0.00837 and −0.00693 to +0.06495 and +0.06638. Both exceed the allowed magnitude of 0.046 after the change. Both versions still fail the separate eleven-eclipse test. This is a shared sensitivity to the optical solution. These four jobs cannot establish how often it occurs across the other reductions, time conventions or held orbits.

## First known-speed check

For the five-pixel input geometry and a noiseless 332 km/s injection, the matched fit recovers 332.00 through both apertures. Assuming synchronous rotation instead gives 333.24 in each. Using 0.60 for gravity darkening when the injection used 0.36 gives 378.13 in each. The latter is a deliberate mismatch, consistent in direction with the [earlier sensitivity test](../../../../../../gravity/compact_binary/j0651/secondary/quadrature/README.md). It shows that agreement across apertures can coexist with a shared error. The noiseless control supplies no estimate of real-world velocity precision.

Use the paired noisy trials to evaluate absolute discrimination between 332 and 342 km/s. Even good separation at that scale would leave GR and rotating storage almost coincident here. Independent information on the companion speed or stellar surface brightness would address that uncertainty more directly than another change to the radiation law.
