# Which part of the prediction failed?

**17 December 2026 · [Original controls and pins](transfer.md) · [Measurements](README.md) · [New studies](#collect-the-studies)**

Treat a discrepancy as a reproducible bug report. Identify the first step at which the state, propagation, detector or uncertainty calculation gives the wrong result. Change one assumption at a time and replay the adverse observation and the passing controls for both advances. Keep a failing physical prediction in the record even after fixing an implementation error.

**Decision.** Correct the J1906 archive reader. Keep the two-pole contradiction and its [inclusive interval](transfer.md#j19060746-a-check-independent-of-the-precession-rate). Keep the J1537 decay discrepancy under both advances. The evidence so far does not justify changing the law for motion, the clock rate or the radiation strength.

## J1537. Localizing the discrepancy

The [three completed studies](transfer.md#node-handoff) cover 109 transfer jobs, 43 resampling jobs and 13 height jobs including evaluations. Every grid completed. Among the 108 stellar states **none** meets every primary constraint under all four Galactic fields, for any of the five advances or either mass calibration. For the alternating advance with the clock as input, all 108 pass the approximate two-error decay screen in BT08, and zero pass in each other field. The GR advance gives the same split. In McMillan the signed scores range from −2.2243 to −2.2119 for alternating and −2.2244 to −2.2120 for GR. Moving the material parameters inside this grid cannot repair those scores.

The more direct check takes the central 95.45% resampling interval for prediction minus measurement. Below are **upper endpoints in fs/s** for the 12 km smooth stress cell trained on clock delay. Lower endpoints are negative. A positive entry puts zero inside. The approximate two-error screen and the direct interval give different answers in the in-plane BT08 case.

| Galactic field | Paired epochs, plane | Paired, Sun +20.8 pc | Close visits grouped, plane | Gaussian errors, plane |
| --- | ---: | ---: | ---: | ---: |
| McMillan | −1.008 | −0.733 | −4.051 | +4.535 |
| Piffl | −0.808 | −0.218 | −3.875 | +4.774 |
| BT08 | −0.157 | +0.131 | −3.213 | +5.401 |
| DB98 model 3 | −0.655 | +0.015 | −3.763 | +4.990 |

Changing Solar height switches inclusion in the paired BT08 and DB98 cases under both advances and both mass calibrations. Removing epoch 3, 5 or 11 separately switches the McMillan paired result for the alternating clock. Keep all epochs. A shift as small as +0.015 fs/s at an estimated tail is especially sensitive to finite sampling. No field or noise model was selected by agreement with decay.

**Reproduce the error calculation.** [The calibration study](schedule.py) injects known sky parameters on the [13 real dates with the released uncertainties](https://arxiv.org/pdf/2110.10590#page=3). Translation equivariance of the linear fit allows zero true parameters. Each noise model uses 16 independent batches of 256 realizations, with 4,096 resamples per batch shared across its realizations. Rates report one- and two-error coverage and the two directions of misses. Monte Carlo errors use the variation between batches. Check the original Gaussian calculation, the inverse-Hessian convention, a fit with the generating covariance known, paired epochs and grouped visits. The last two use percentile intervals. The calibration is for parallax. It cannot certify coverage of the nonlinear orbital decay by itself.

The diagonal and random-only files share positions. Subtract their variances to obtain the nominal systematic component. Test independence, the three close pairs sharing systematics, a persistent offset per coordinate, positive or negative within-visit correlation, half the systematic amplitude, random errors alone, a deliberately adverse systematic aligned with the parallax sign and standardized Student t noise with five degrees of freedom. These are sensitivity assumptions. The coverage experiment cannot identify the actual noise process.

**Check whether the same state can explain both discrepancies.** [The joint fit](link.py) starts from periastron advance and Shapiro shape with the [phenomenological timing measurements](https://arxiv.org/pdf/1402.4836#page=7). Retain the frozen prediction first. Then minimize the extra weighted squared error over five timing inputs and three astrometric parameters, eliminating the two sky offsets exactly. Verify the sky penalty against all 26 signed coordinate residuals. Use both advances, four Galactic fields, two Solar heights and the eight Gaussian covariance choices. Vary the assumed correlation of the two radio targets through −0.6, 0 and +0.6 as a sensitivity. Other timing inputs are treated as independent. The solver limits shifts to four whitened units and the available field grid. Inspect active bounds and gradient diagnostics.

| Pilot using quoted diagonal errors, McMillan, Sun in plane | Parallax (mas) | Delay (µs) | Apparent decay (fs/s) | Extra squared error |
| --- | ---: | ---: | ---: | ---: |
| Alternating before adjustment | 1.06090 | 2063.783 | −144.308 | — |
| Fit delay | 1.06090 | 2070.715 | −144.304 | 2.380 |
| Fit decay | 0.92180 | 2063.784 | −136.618 | 1.814 |
| Fit both | 0.92185 | 2070.716 | −136.618 | 4.192 |
| GR advance, fit both | 0.92184 | 2070.716 | −136.618 | 4.192 |

The measured targets are 2070.8 ± 0.5 µs and −136.6 ± 0.3 fs/s. The pilot separates two effects. Moving the shape by −1.53 quoted errors adjusts the clock delay with very little change in decay. Adjusting the parallax changes the transverse correction from +53.49 to +61.65 fs/s in the two-target fit. The fitted distance uses decay information. It must never become an independent distance prior for another decay test. Costs are relative to the astrometric minimum of 16.901 with timing inputs at their measured centres. They are diagnostic, with the original joint covariance unknown.

## J1906. Reproducing a failure at the instrument

**Completed angle forecasts.** All 160 jobs in [the earlier angle study](transfer.md#node-handoff) completed. The evaluation `77bd0fd6fedb429f8c819ce4b493450c` reports convergence and accounts for all 76 [Table S2 estimates](https://arxiv.org/pdf/1909.06212#page=35) in each full partition. Root mean squared prediction errors in degrees using printed weights follow. Each time cut trains only on earlier dates. The first trains on BON and ASP and predicts PUPPI. Receiver and date omissions refit after excluding each group.

| Model | Before 55100 | Before 56500 | Before 57000 | Omit receiver | Omit date |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed axis, alternating advance | 2.009 | 1.576 | 0.621 | 2.205 | 1.630 |
| Fixed axis, GR advance | 2.009 | 1.576 | 0.621 | 2.205 | 1.630 |
| Drifting axis, alternating advance | 2.069 | 1.591 | 0.588 | 2.219 | 1.636 |
| Fixed axis, fitted precession | 4.941 | 2.882 | 1.381 | 4.197 | 1.588 |
| Constant sightline | 10.454 | 7.056 | 4.434 | 10.008 | 7.345 |
| Linear sightline | 3.040 | 1.680 | 0.385 | 2.758 | 1.718 |
| Quadratic sightline | 5.282 | 2.606 | 1.244 | 4.449 | 1.576 |

The orbit-constrained spin rate transfers better to a new receiver than the freely fitted rate under all three weighting schemes. A quadratic trend is competitive for isolated dates, and a linear trend wins the latest printed-weight time cut. The result supports retaining the constrained rate in the channel test. Both advances share a leading spin law, calibration and much of the readout. The test cannot distinguish their underlying mechanisms.

**Implementation issue.** The new [reader](channels.py) originally tried the SUBINT sample time, which is missing in some files and can describe acquisition instead of the folded bin. Some primary centre frequencies are zero. The history DM field is zero even when the subintegration records the dispersion measure. Using it produced identical pulses with positive, negative and zero corrections. For these archives use the final HISTORY bin duration, SUBINT DM, and a mean channel frequency if the primary value is zero. In eight checked profiles the correct dispersion sign gave stronger integrated pulse structure than either control. The [window pass](windows.py) read all 47 files. [Tests](test_channels.py) check the timing values, the shift direction and the complex rotation. This fixes our new reduction and leaves the published impact angles intact.

**Observation protocol.** Use the [calibrated profiles](https://zenodo.org/records/3354349), linear-feed cross products or IQUV as appropriate, the early BON 90° correction and the [published 152.3 rad/m² rotation measure](https://arxiv.org/pdf/1909.06212#page=19). Use the [IAU position-angle convention](https://psrchive.sourceforge.net/manuals/psrmodel/). Check both the [PSRCHIVE dispersion constant](https://psrchive.sourceforge.net/classes/psrchive/namespacePulsar.shtml) and the [cold-plasma coefficient](https://events.sarao.ac.za/event/12/contributions/375/attachments/179/370/DARAPulsarTiming_HartRAO20241113.pdf#page=13) with the same DM. This changes the delay convention only. It does not re-estimate DM.

[The new test](readout.py) removes each date from the impact-angle fit with a 0.1° error floor, predicts both angles and then fits phase and a constant position-angle offset using just one frequency subset of the withheld observation. Compare alternating channels in both directions and low versus high frequencies in both directions. Use the training intensity for phase alignment and its linear polarization threshold of 1.5 off-pulse intensity standard deviations to choose bins. Mask a 3° window around the estimated interpulse inflection at the eight near-pole epochs as a sensitivity. Use the published central geometry with training channels to locate that mask. Preserve the unmasked data. Repeat the late measurements without the main-pulse window after MJD 56950.

Score the squared component of measured Q+iU perpendicular to the predicted polarization line in units of off-pulse noise. The unknown signed amplitude is profiled in each bin, so the forecast tests direction only. Use one RMS for Q and U per subset and retain their noise ratio. Keep the two pulse contributions and signed residual sums in the parent files. Repeated splits share observations and the two channel groups share instrument calibration. Phase windows were inspected before the study. These are retrospective checks.

| Pilot | Common phase, alternating | Common phase, GR advance | Two phases, alternating | Reversed angle control | Constant control |
| --- | ---: | ---: | ---: | ---: | ---: |
| MJD 56145.1, even to odd, 405 bins | 440.037 | 440.037 | 426.683 | 1185.801 | 1461.795 |
| MJD 56743.4, low to high, 361 bins, unmasked | 412.032 | 412.032 | 411.655 | 398.549 | 463.667 |

Lower is better within a row. The second row is adverse. Masking the near-pole region leaves 403.409 for alternating against 389.876 for the reversed control. Compare the opposite split, phase bounds, convergence, all receiver groups and the squared-error totals before deciding whether separate emission phases generalize. A better two-phase fit on one disputed date cannot invalidate its impact-angle estimate.

## Collect the studies

The three studies contain 587 jobs including automatic evaluations in the shared queue. Check all three evaluations and the remaining [J1757 runs](../action/distance-windows.md). The earlier J1757 selection using later spin completed and was fetched as `410256762bfa4d48a223a95d60afbbfc`. For the archived 13.85 kpc, field 0 example both advances select uniform stress, 14 km, solution 2 and fail all four screens. Await the paired spin audit before interpreting the other searches. Keep calculations and tests on the nodes.

| Study | Private pin | Evaluation |
| --- | --- | --- |
| [j1537-schedule, 145](https://scheduler.invalid/?study=5a745c23e10c46b48cd2cdbcc815a184#studies) | `52133131982c83ca650816a78ad19cbf636225db` | `8d0c66e47c53464cba6d332b24679971` |
| [j1906-readout, 377](https://scheduler.invalid/?study=c27d2fa4022e4aaf93c92344219d6a4e#studies) | `f59b5a0b1984c4501cf21227076549b0363256cc` | `ea513a032a6642ed8f4446940aea943f` |
| [j1537-link, 65](https://scheduler.invalid/?study=8376a04ba7fc49709cf7b9f26985deb7#studies) | `5ffc9af4ad544dcd41a27e789d65b4d2510adb91` | `89cc7de6dacc412fa7210e9c30a62ac6` |

~~~sh
python3 -S -m rip_queue.client studies
# Fetch each completed evaluation and read readings.json in its evidence
python3 -S -m rip_queue.client fetch 8d0c66e47c53464cba6d332b24679971
python3 -S -m rip_queue.client fetch ea513a032a6642ed8f4446940aea943f
python3 -S -m rip_queue.client fetch 89cc7de6dacc412fa7210e9c30a62ac6
~~~

Pilots at those three respective pins were `c89294d1d20a40e48a7e210e28c59e88`, `7d896d3b0c8841498c45361e8aaedb2b` and `d43d01712b8547a38c430938bce8befc`. They passed two, five and two tests. The earlier profile pilots at `8dba5c1988c68a8c4f0e76f0aaaad17d8ccb5bd3` were `49f5ec7ae3904b0583bfad938a2c298b` (disputed date), `3340278e4fc7473398ea96e33d999cf4`, `7f268ca874cd4c6ba6eb17431e51d461`, `93644fc92f3a4564bac1584860ef2c5a` (near pole) and `13f92b1e34bc4e2cb506a4ae5054844b`. The later revision adds the late interpulse control.

| Reader investigation | Job | Private pin |
| --- | --- | --- |
| Missing sample time | `7ccd483459794f74b6f4dbe243d1b796` | `3e2f0c03a4a4f956cf6c83bfe84cba9194490a5b` |
| Zero centre frequency | `06ba8daaf3e848bd88eb58cc9e771191` | `f5895c366db534a9d88814355842e07a896e6b0e` |
| Zero history dispersion | `30bb34f3ecfd48d6959d2462d0c6cbc8` | `587434130d13bbfa697be336e90786eea770b0c0` |
| Corrected dispersion | `9e37687486d34ac5a1948888b9cb04bf` | `3792c68e7668b7bea60e86992a8b1f62853c8bfd` |
| All windows | `20c6403be03544358ae136cd59eadb83` | `b5d6aae2a258f1fe45bf80ffdf7198d861317de6` |
