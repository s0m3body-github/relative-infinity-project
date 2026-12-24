# What the Gemini velocity test resolved

22 December 2026 · [Matched protocol](matched.md) · [All fitted reductions](matched.json) · [Injection protocol](inject.md) · [Recovery results](inject.json) · [Separate directional replay](../../../tide/README.md)

All 400 optical jobs and 390 injection jobs returned. The [independent check](../../../tide/optical.json) found a feasible converged training solution in every one of the 320 full and 1,280 fold comparisons. It retained 80 failed attempts in the full fits and 323 in the folds. In 10 full and 81 fold comparisons the predicted rotating rate varied by more than two printed eclipse errors among converged starts within one loss unit of the best. These ranges measure local fitting sensitivity. For the circular Roche five-pixel fits at 95% spin the new coordinates recovered the six Brown folds and five spectroscopy folds previously missing.

## Spin, calibration and timing

Counts below use five overlapping instrument reductions per entry, 95% rotation in both optics and timing, and Roche shapes. The pairs show the number of prompt GR and material-rotation passes. The finite tidal direction reproduces all the GR decisions in the table.

| Aperture and external box | Eclipse delay | Survey | Preliminary clock |
|---|---|---:|---:|
| Five, Brown | Circular or fitted, each | 0 / 0 | 0 / 0 |
| Five, updated spectroscopy | Circular or fitted, each | 0 / 0 | 0 / 0 |
| Seven, Brown | Circular | 5 / 5 | 2 / 2 |
| Seven, Brown | Fitted | 5 / 5 | 1 / 1 |
| Seven, updated spectroscopy | Circular or fitted, each | 4 / 4 | 0 / 0 |

Only the inclusive and finer reductions pass the preliminary circular Brown test at seven pixels. The nominal speed is 330.24 km/s, versus 331.59 and 331.65 respectively. At 99% or 100% spin all five pass that timing check. For synchronous surfaces with timing held at the old 95%, all five material-rotation forecasts also pass. The measured brightness cannot establish these spin choices. At 95% the four-fold held sum of variance-weighted squared residuals changes by −0.0211 at five pixels and +0.0063 at seven relative to synchronous rotation for the nominal circular Brown case. The paired resampling intervals are [−0.0519,+0.0055] and [−0.0475,+0.0571]. Across 80 comparisons, 18 favor 95% by the held stability rule and 62 leave the direction unresolved. The 99% and 90% variants have 16 and 17 favorable directions respectively. No geometry here passed the eleven adverse eclipse times.

## Known speeds on the actual shutter schedule

The table gives strict correct classifications out of 64 noisy draws per injected speed with the correct surface law. The first pair uses the 322 km/s cut, the second the 337 km/s cut. The last column changes only the injected speed, leaving the noise realization paired.

| Source geometry | Aperture | 312 / 332 correct | 332 / 342 correct | Median recovered change for +10 km/s |
|---|---:|---:|---:|---:|
| Five | 5 | 35 / 43 | 35 / 38 | +10.01 |
| Five | 7 | 36 / 36 | 35 / 32 | +9.95 |
| Seven | 5 | 37 / 43 | 35 / 40 | +10.07 |
| Seven | 7 | 37 / 36 | 34 / 32 | +9.89 |

All four paired series order 342 above 332 on all 64 draws. There were no failed fits or ties in these matched classifications. Boundary contacts remain included. At 332 km/s in the five-pixel source geometry the 2.5% and 97.5% sample error quantiles were −65.03 and +80.36 km/s for aperture five, −72.10 and +87.25 for seven. The noiseless matched control recovers 332. Changing the gravity darkening coefficient from 0.36 to 0.60 instead gives about 378.13 in both apertures. Allowing extra brightness harmonics puts 49 and 52 of 64 noisy estimates on a boundary at that speed. The paired signs preserve within-orbit residual patterns but can remove persistent instrumental bias. The result gives no independent measurement of the actual companion's speed.
