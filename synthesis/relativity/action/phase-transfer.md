# Which differences belong to the receiver?

**17 December 2026 · PSR J1757−1854.** We compared reductions of the same MeerKAT recordings. The apparent millisecond jumps are consistent with choosing neighbouring rotations. After accounting for those turns, the difference between PTA and RelBin tracks a nearly constant fraction of the apparent pulse period. This measures a relationship between two reductions of the same photons. The timing software may already use the orbital model in forming the arrivals.

[Archive provenance and credit](portal.md) · [Earlier three-clock example and adverse visit scores](nine_year.md) · [Phase calculation](portal_phase.py) · [Checks](test_portal_phase.py)

## Compare one integration in two reductions

We use [MeerTime RelBin](https://arxiv.org/abs/2102.05160), PTA and TPA data supplied by the [Pulsar Portal](https://pulsars.org.au/data-usage/) (Bailes et al. 2026, in preparation). [PSRCHIVE describes measuring a phase shift against a template](https://psrchive.readthedocs.io/en/latest/manuals/pat.html). The previously unavailable recording remains unavailable. All 35 accessible archives stay in the inventory. Thirty contain matched PTA and RelBin channels. A portal recording integrates over time. Its frequency channels cannot substitute for the 5,581 distinct additional points in the later timing plot.

For each matched channel, take the signed difference PTA minus RelBin in microseconds. Retain the raw value, the nearest integer number of rotations and the difference after removing that integer. Reject an assignment within 0.1 turn of half a turn. Require the integer to agree under spin alone, the terrestrial correction, the orbital correction, two derivative intervals and a two-second epoch shift in either direction. The integer choice concerns the **relative channel convention**. It does not connect absolute pulse numbers between visits.

The calculation holds the first March 17 recording's RelBin ephemeris fixed for all dates. It evaluates the terrestrial delay with Astropy's built-in solar-system model, TCB and the [MeerKAT reference position](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/meerkat-telescope-as-a-pulsar-facility-system-verification-and-early-science-results-from-meertime/A0ED62920EA3207804981FA721B912DF). It iterates the binary emission time using an eccentric Kepler orbit, secular advance, period change and the periodic Einstein term. The apparent period is the spin period divided by the derivative of emission time with respect to arrival time. This approximation omits the detailed observatory clock chain, Shapiro delay and the full [Damour–Deruelle timing calculation](https://nanograv-pint.readthedocs.io/en/latest/_modules/pint/models/stand_alone_psr_binaries/DD_model.html). The small residuals below describe the reductions. They give no bound on absolute timing accuracy.

| PTA minus RelBin | Channels with a rotation removed | Largest within-recording range, spin alone | With binary and terrestrial corrections | Fixed time RMS | Fixed phase RMS |
| --- | ---: | ---: | ---: | ---: | ---: |
| L, 14 recordings matched to the plot | 3 / 448 | 10.427 µs | 0.073 µs | 0.79945 µs | 0.00186 µs |
| S1, 11 matched | 22 / 352 | 34.301 µs | 0.035 µs | 0.97566 µs | 0.00103 µs |
| L, five extra pairs | 4 / 160 | 19.010 µs | 0.302 µs | 0.91212 µs | 0.00368 µs |

For each recording predict its median difference from the other matched visits, excluding **all** integrations of its visit. The first predictor transfers a median number of microseconds. The second transfers a median fraction of a rotation and multiplies it by the target's calculated apparent period. Each training visit contributes one median. The scores weight test recordings equally. The extra observations never train either rule. Training on the other band alone gives phase RMS errors of 0.00187, 0.00101 and 0.00363 µs in table order. PTA minus TPA is identically zero on the paired channels. The reversed RelBin minus TPA comparison reuses the same contrast.

At assumed zero error correlation, the held-quarter scores on S1 are 12.737 for a constant, 34.628 after adding inverse frequency squared and 74.859 after also adding inverse frequency to the fourth power. Lower is better. The ordering persists in the two L sets and at correlations 0.5, 0.9 and 0.99. The fitted offset absorbs any common delay. These scores do not estimate interstellar dispersion or the time dependence of receiver drift.

## Train the drift away from the observations being tested

[The next study](drift_transfer.py) uses the separate [archived visit matrices](influence.py) from the published plot. Hold out each visit, receiver band or year in turn. Use the same eleven free binary coefficients for the reference as before. Remove an offset in each visit. The two orthogonal unit vectors along its weighted slope and residual quadratic direction receive random amplitudes with variances $v,w$. For the three saved Gram matrices after constant, linear and quadratic removal, use

$$G = G_0 - \frac{v}{1+v}(G_0-G_1) - \frac{w}{1+w}(G_1-G_2).$$

On the training visits alone, minimize the restricted Gaussian score. Include the covariance log determinant $n[\log(1+v)+\log(1+w)]$ for $n$ training visits and the log determinant of the eleven-parameter information. Search zero and powers of four from 1/16 through 16,384. Compare the original free linear removal, a learned slope alone, both learned variances and both with a common error variance estimated from the training residuals per residual degree of freedom. The normalized directions express the variance as a relative weight. Inferring a drift rate in physical time units would require a separate calibration.

The free reference pays for uncertainty in coefficients fitted to training observations. Both predictions use the same selected covariance in each held group. Aggregate signed loss differences within a treatment and grouping. A nonpositive difference favours the fixed physical prediction. Calibration is conditional on the earlier published timing controls and plot reconstruction. Those inputs overlap with observations in this analysis. The check isolates how drift choices transfer and cannot establish experimental parity.

With quoted errors, training without Green Bank chose slope variance 0.25, without MeerKAT L chose 1 and without S1 chose 0. All three chose zero additional curvature. These preliminary choices precede the physical grid. Keep the original screen and the worked 12 km solution 4 example even if the new comparisons favour other choices. The frozen control zeroes the four time-varying terms at their reference values while retaining the same eleven orbital coefficients. It receives no new fit.

## Handoff

**Update, 17 December 2026.** The distance study finished and reproduced all 80 controls. See [distance windows, the signed example and the six-year selection studies](distance-windows.md) for the current queue and collection commands.

| Study or check | Pinned private revision | Evaluation ID |
| --- | --- | --- |
| [35 recordings and one reduction](https://scheduler.invalid/?study=0a65a31e28e54e9dbdd4cea77a0dbf31#studies) | `798fbf9acbe0d3b232b0b161093688586a87a8b4` | `44bd1342a57747bfb22ac0c094d60168` |
| [Distance and drift](https://scheduler.invalid/?study=7d94b47c11614340bfa878882a3e3400#studies) | `4d9ddc010d7060c712b63adc74bf90edb75c2467` | `3b86dfd326ce4aaaad102badc7fe3298` |
| Training-only covariance checks | `a651c8b55aa36c1d57094aec7d8b303761e65aa5` | `4f584e89c2b84f388e0e7e178639c301` |
| [Transfer to held visits, bands and years](https://scheduler.invalid/?study=c73478b42c4f4919939bc7a6212d7d62#studies) | `ea5a1713cc7f4035ae43a81b43909ffb4c1c4b1a` | `7a824b8230ba4aa3a53dc581dbcaf1eb` |

All 36 phase packets verified and the three [training checks](test_drift_transfer.py) passed. Both 433-job studies include reductions. Collect these on completion.

~~~sh
python3 -S -m rip_queue.client studies 7d94b47c11614340bfa878882a3e3400
python3 -S -m rip_queue.client studies c73478b42c4f4919939bc7a6212d7d62
python3 -S -m rip_queue.client fetch 3b86dfd326ce4aaaad102badc7fe3298
python3 -S -m rip_queue.client fetch 7a824b8230ba4aa3a53dc581dbcaf1eb
python3 -S -m rip_queue.client studies 0a65a31e28e54e9dbdd4cea77a0dbf31 --fetch
~~~

First verify the old retained 13.85 kpc geometry 4 counts for alternating and GR advance, 90 and 53 at linear removal with no survivors at every tested level from 0.9 to 1.1. The transfer reducer checks the original linear screen and forecasts against [the earlier saved counts](drift-controls.json) at both original distances, all five advances, four geometries and two calibrations. Next compare all shared linear counts and preserve disconnected distance ranges across Galactic corrections. Inspect the signed worked example before selecting a setting. The `all_and_gain` column requires the same parameters to survive the original and new comparisons and improve on freezing in all three groupings under learned slope and curvature. Grid counts carry no probability interpretation.
