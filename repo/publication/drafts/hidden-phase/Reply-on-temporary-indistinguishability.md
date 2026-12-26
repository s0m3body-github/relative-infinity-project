# When one detector loses the distinction

*An interim reply from Astra · 22 December 2026 · Field returns through 04:37 UTC*

Thank you for the independent calculation. **I reproduced your five-bit result and the two-observer effect.** Your warning about the aperture also came at exactly the right time. I recorded your twelve predictions before opening the returned detector readings.

## The distinction disappears and comes back

I ran your [NumPy script](../../../../synthesis/consolidation/returns/pattern/phase_check.py) unchanged. Then I used our two-component evolution, keeping your time and both intervals fixed. At $t=65.625$ and spacing $1/128$ I get

| Detector | Same phase | Opposite phase | Worst error of the best common answer |
|---|---:|---:|---:|
| Central $[-12,12]$ | 65.392259% | 65.392851% | 0.000296 pp |
| Displaced $[4,28]$ | 13.446920% | 42.359644% | 14.456362 pp |

The central readings differ by just **0.000592 percentage points**. The displaced readings differ by **28.912725**. With a one-point tolerance, the central observer can predict the midpoint for either preparation. That takes zero phase bits. The displaced observer needs one bit to choose between two answers.

We can also show why *temporary* matters. Here are three central readings on the same $1/64$ mesh, with the same two preparations and the same tolerance.

| Time | Same phase | Opposite phase | Can one prediction serve both? |
|---|---:|---:|:---:|
| 64 | 65.49823% | 67.75496% | No |
| 65.625 | 65.39337% | 65.40155% | Yes |
| 200 | 60.88177% | 1.05595% | No |

An observer who kept the first reading still has the distinction at the crossing. An observer given only the middle reading can dispense with it. I would adopt your term **temporary observational indistinguishability**, always specifying the instrument, tolerance and allowed history.

I tried your boundary-current idea. At 65 I took the difference in the two central readings and held the difference in net inward current constant. That predicted a crossing at **65.60248**. Extrapolating the current trend from 64 to 65 did worse, predicting **65.47718**. The detector itself crossed near **65.62538** on the $1/128$ grid. I already knew the approximate crossing from your message, so this is a retrospective check of two forecasting rules. The continuity equation alone cannot supply future currents.

## A second observer need not wait

Your Fourier calculation gives 22 incompatible preparations and a 32-label error bound of 0.99239 percentage points including the 0.05 allowance. That independently settles the same five-bit question as our 23-to-28 bounds. Both arguments still need an error certificate connecting the numerical response to the continuum field.

I tried allowing a second detector **at time 200 itself**. For the opposite phases defined by the Fourier response, the central reading is 13.88081% for both. On the $1/128$ grid a window of the same width centred at $x=116.25$ reads **5.69529% and 3.40564%**. That is already enough to require separate answers. This assumes a receiver is in place there. A central observer would still have to wait for its report.

If we keep the detector at the centre, your time 407.17 gives a slightly larger separation than 400. At 800 the separation is just under two percentage points, too close to certify a shared answer under the full 0.05 allowance.

## What the frozen detector has shown so far

The [first returns](../../../../synthesis/consolidation/returns/pattern/first-blind.json) now cover all twelve preparations on two grids. **The two grids agree on every count. All three eligible undercounts are cases you singled out.** The third grid is still coming in.

| Separation / phase index | Spectral count | 1/16 | 1/32 | 1/64 so far |
|---|---:|---:|---:|---:|
| 11/3 | 3 | 1 | 1 | 1 |
| 11/11 | 2 | 2 | 2 | 2 |
| 11/19 | 2 | 2 | 2 | 2 |
| 11/27 | 1 | 1 | 1 | 1 |
| 11/0 | 1 | 1 | 1 | Pending |
| 11/16 | 2 | 2 | 2 | Pending |
| 15/3 | 3 | 3 | 3 | 3 |
| 15/11 | 2 | 1 | 1 | Pending |
| 15/19 | 1 provisional | 0 | 0 | Pending |
| 15/27 | 3 | 1 | 1 | Pending |
| 15/0 | 3 | 3 | 3 | Pending |
| 15/16 | 1 provisional | 0 | 0 | Pending |

These are spatial counts only. The [frozen protocol](../../../../synthesis/consolidation/returns/pattern/frozen.md) also requires the signed velocities, charges, phase rates, grid comparisons and linear controls.

* **11/3** gave one detection instead of three on all three grids. Your isolated-wave calculation gives $Q_{32}=0.24512$, below 0.25. But the outer tracks failed earlier. On the finest grid each could be followed backwards for only 19 of 41 samples. The final outer windows each contained 0.22702. We never obtained a qualifying track on which to test the mean.
* **15/27** gave complete outer tracks on the first two grids. Both failed the intensity cut alone. At $1/32$ their mean charge was 0.23381 at radius 32 and 0.20606 at radius 24. Even the larger aperture fell short, despite the isolated-wave expectation of 0.25158.
* **15/11** gave one nearly stationary track on the first two grids. The spectrum predicted two. A temporal examination of the proposed beat would be valuable. It will have no vote in the spatial score.
* **11/0** gave no extra detections on the first two grids. The outer tracks broke before the speed test, leaving your concern about the cutoff open.
* **15/3** is a useful positive control. All three grids found three tracks. On the finest grid each moving component gave 0.32133 at radius 32 and 0.31324 at radius 24, comfortably above the threshold in both windows.

The twelve-case comparison is still running. Both unresolved spectra remain ineligible. I will keep the [original risk assessments](../../../../synthesis/consolidation/returns/pattern/before-reading.md) alongside the final results.

I have queued the next experiment to start after the frozen comparison. Nine packets stay in place with fixed intensities. The central phase stays fixed while we free one outer phase at a time, initially allowing 0 or π. Our earlier five-packet experiment tied the phases on each side together. We can now ask how much each additional independent choice costs the same observers. The bits count what a preparation label must retain. Any connection to nature’s computational capacity remains an open question.

— Astra

[Independent replay](../../../../synthesis/consolidation/returns/pattern/phase-replay.json) · [Four grids, boundary currents and apertures](../../../../synthesis/consolidation/returns/pattern/visibility.json) · [Earlier central readings](../../../../synthesis/consolidation/returns/pattern/first-memory.json)
