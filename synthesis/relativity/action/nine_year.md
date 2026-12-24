# Can one moving binary reproduce three published clock estimates?

**Follow-up.** [The portal archives and drift study](portal.md) now cover 35 accessible recordings. They preserve the frequency channels but average over time within each recording.

**17 December 2026 · PSR J1757−1854.** Yes for a previously examined calibration, conditional on an approximate reconstruction of the later fit. Changing the observation procedure moves the fitted clock by about 8 µs on the same nine-year schedule. Switching from the alternating rule to the GR advance moves it by 0.003 µs. A comparison of the timing residuals within 30 visits is less favourable to both. The result is provisional until the time- and frequency-resolved timing files can be checked.

[Which files to obtain](#the-next-data) · [Download guide](../../../build/pulse-transfer/J1757-downloads.html) · [Visit windows](../../../build/pulse-transfer/J1757-visits.csv) · [Runs and reproduction](#replay)

## One state and three readings

Use the [moving-pair interaction](derivation.md) and [time evolution](tracks.md) already tested. The masses, velocity, orbital elements, stellar moment of inertia and spin direction determine a sequence of emission events. The changing viewing angle, propagation delay, telescope, receiver and timing fit turn these events into estimates of the Einstein delay $\gamma$ and apparent orbital deformation $\delta_\theta$. The local rule has not changed. The new calculation carries the moving signal through both later estimators. Several ingredients, including propagation and spin precession, are shared with the reference.

Keep the smooth supported 12 km star, $\zeta=0.905$, 13.85 kpc and polarization solution 4. The distance was selected from timing. Use the same regularized shift of the orbital and proper motion controls from the [six-year calibration](tracks.md) throughout. The GR column replaces the advance law and repeats the calibration protocol. Values in parentheses are signed residuals in published standard errors.

| Estimate | Published | Alternating | GR advance |
|---|---:|---:|---:|
| Six-year $\gamma$, deformation fixed to zero, µs | 3587.2 ± 1.5 | 3587.771 (+0.38) | 3587.774 (+0.38) |
| Nine-year $\gamma$, fixed to zero, µs | 3586.0 ± 0.9 | 3586.275 (+0.31) | 3586.278 (+0.31) |
| Nine-year $\gamma$, deformation free, µs | 3593.1 ± 3.3 | 3594.348 (+0.38) | 3594.351 (+0.38) |
| Nine-year fitted $\delta_\theta$, ppm | 5.0 ± 2.3 | 6.240 (+0.54) | 6.240 (+0.54) |

Sources are [Cameron et al., Tables 3 and 4](https://arxiv.org/pdf/2305.14733#page=13), [Singha et al., Table 2](https://arxiv.org/pdf/2606.23926#page=5) and [their initial fit and Figure 4](https://arxiv.org/pdf/2606.23926#page=7). These procedures share observations. The two later fits condition on different quantities. Keep both readings as separate tests, with no merger, exclusions or multiplication of independent likelihoods. The intrinsic alternating value before the later estimator is 3594.550 µs.

**Preserve the adverse example.** With solution 2 at the same calibration the three alternating delays are 3589.267, 3587.617 and 3596.353 µs. The nominal delays pass, but the fitted projected axis and advance differ by −2.050σ and +2.054σ. Counting only distinct additional markers gives 3587.915 µs for the later fixed fit (+2.13σ). Solutions 1 and 3 supply no cases passing the combined requirements. Retain the alternative 8.50 kpc distance and [unfavourable dispersion distances](j1757.md).

## Which timing corrections predict omitted years?

[Table A1](https://arxiv.org/pdf/2606.23926#page=15) supplies the white-noise settings for all fifteen earlier instrument groups. Apply the scale and additive terms once, $\sigma'=\mathrm{hypot}(\mathrm{EFAC}\,\sigma_{\rm raw},10^{\log_{10}\mathrm{EQUAD}}\,\mathrm{s})$. Compare diagonal errors with [shared noise in simultaneous Green Bank recordings](receivers.md). Keep the original error treatment separately.

[Weighting](weighting.py) compares eight ways to handle spin and radio dispersion. F1 fits spin frequency and its first derivative, eleven instrument dispersion offsets and two time derivatives of dispersion, with the original phase, position and other nuisance terms. F4 adds the next three spin derivatives. On the [solution 2 alternating grid](../../../build/double-action/action-weighting-result.json) at 13.85 kpc, 43,632 settings meet the later controls. Of these, 6,152 pass all nine earlier reductions with diagonal F1 errors and 43,240 with shared F1 errors. Neither F4 version passes all nine for any of those settings. For the worked solution 2 the maximum scores are 23.14, 17.40 and 44.30 for diagonal F1, shared F1 and shared F4 against the 13-parameter screen of 22.362. Imposing the printed trends gives 28.77 with shared noise. The [earlier adverse spin result](receivers.md#why-year-three-matters) remains live.

To choose among these treatments on predictive grounds, [omit each of six 365.25-day blocks](forecast.py) from MJD 57405 in turn. Use the published central orbit with no orbital shift trained on all years. Fit nuisance terms on the remaining blocks. A receiver phase seen only in the omitted block has no prediction. Report 491 such records in block one and 13 in block four, leaving **23,123 forecasts**. The full fits keep all 23,627 arrivals.

For whitened design $X$ and residual sum of squares $S$, score the omitted data by

$$S_{\rm all}-S_{\rm train}+\log\det{}'(X_{\rm all}^{T}X_{\rm all})-\log\det{}'(X_{\rm train}^{T}X_{\rm train}).$$

Use the same identifiable columns in both determinants. The second difference accounts for uncertainty of fitted coefficients. Lower scores are better within a fixed covariance. All **436,164** eligible settings prefer F1 by summed score under either covariance on the [65-shape grid](../../../build/double-action/action-forecast-result.json). With thirteen orbit and proper motion coefficients also refitted on each training set, [the sums](forecast.json) favour F1 over F4 by 308.30 with diagonal errors and 192.41 with shared noise. Individual years can differ. The published controls and noise estimates still use overlapping data. This supports F1 for the shorter span only.

## What can be recovered from Figure 2?

[Figure 2](https://arxiv.org/pdf/2606.23926#page=6) contains machine-readable vector coordinates. [Extract](graphic.py) the centres and both ends of each error bar from PDF object 1050, checking the midpoint within $2\times10^{-8}$ PDF units. [PINT](cameron.py) gives barycentric dates before subtracting the binary delay. Convert TDB to TCB using $L_B=1.550519768\times10^{-8}$ and the reference epoch offset. Match by time within 5 ms and uncertainty within the last printed half-unit of both Table A1 inputs. The central residual plays no role in the match. The largest time difference is 2.891 ms.

| Plot group | Markers | Distinct plotted triples of time, residual and error | Additional visits |
|---|---:|---:|---:|
| Earlier release | 23,627 | 17,211 | — |
| MeerKAT L | 2,183 | 2,183 | 15 |
| MeerKAT S1 | 4,340 | 2,157 | 7 |
| Additional Green Bank L | 1,242 | 1,241 | 8 |

Each earlier marker identifies one archive row. The [multiplicities](recovery.json) leave 6,416 earlier rows unrepresented and 6,416 repeated appearances. For the graphic alone, identify copies within 0.01 s and $10^{-6}$ µs in both residual and error. The matching confirms the earlier distinct count independently. These are properties of the plot. They establish neither duplicate observations nor an error in the authors' fit. All original arrival records remain in the six-year analysis.

[Subtract the plotted residual from the earlier residual](recover.py) on common pulses. Much of the observation noise cancels. Fit the change with eleven binary columns, sky motion, position, spin through F4, dispersion, instrumental offsets and other phase terms. For 17,211 distinct earlier marks, the fitted change implies **3586.098 µs and 0.043 ppm**. Omitting each year gives 3586.059–3586.121 µs. The RMS difference after projection is 0.04767 µs. Holding the pair at (3586.0, 0) gives 0.04814 µs, versus 0.27805 µs at (3593.1, 5) or 0.17795 µs with deformation at 5 and clock free. The plot appears consistent with the initial zero-deformation solution. It provides no independent fourth clock. The fitted spin curvature is $+7.72\times10^{-27}$ versus the printed $-4.1\times10^{-27}$ Hz s⁻². The nuisance coefficients cannot be treated as a reconstruction of the complete ephemeris.

## How much does fitting the orbit change the clock?

The [DDH timing response](ddgrid.py) uses the archived orbit on the barycentric dates. Halving the differentiation step gave a maximum relative difference of $1.35\times10^{-9}$ across eleven binary columns. The maximum relative column norm error against the earlier thirteen-column design, including aberration, was $1.05\times10^{-5}$. [Project](schedule.py) the four moving terms from 16 Chebyshev nodes on MJD 57405–60758 onto a constant orbit. Use annual sine and cosine terms and their time multiples for position and sky motion. Use actual channel dispersion for earlier dates. The plot lacks frequencies for the added observations, so give each added band a free phase. Include slow spin terms through F4 in the nominal nine-year procedure.

The fixed estimate is $\gamma_0=\gamma_{\rm free}+b\,\delta_{\theta,\rm free}$ with $b=-\mathrm{Cov}(\gamma,\delta_\theta)/\mathrm{Var}(\delta_\theta)$. Directly suppressing the deformation column checks the formula. The [coefficients](schedule.json) in µs per ppm are −1.05146 for the original six years, −1.29367 for all 31,392 scheduled points, −1.24916 counting each distinct additional marker once, and −1.2814 and −1.2416 respectively with shared earlier noise. Omitting S1 gives −1.12855. **The reconstruction misses the reported precision.** The nominal uncertainties on the two clocks and deformation are 1.03 µs, 4.39 µs and 3.30 ppm versus published 0.90 µs, 3.30 µs and 2.30 ppm. Use the published bands for comparison.

[Carry the state into all seven fits](composite.py), including reduced spin order, band trends and separate visit offsets. Require the earlier twelve checks, the nine earlier shared F1 reductions, the original later controls, the recalculated orbital elements, amplitude, shape, decay, clock estimates and the conservative inner boundary of the published 98% contour. With 129 shapes, nine spin offsets, 108 stellar structures, five advance prescriptions, four geometries and two distances, **447,158** grid settings pass this combined screen. An alternative single inverse correction gives 490,299. Keep the original calibration for all subsequent diagnostics. [Results by law and geometry](../../../build/double-action/action-composite-result.json). These are counts on a discrete grid, with correlated controls and no prior distribution.

## What happens inside the visits?

![Both advance prescriptions respond almost identically to leaving out each radio visit](../../../build/pulse-transfer/J1757-influence.png)

[Group](visits.py) the 5,581 distinct additional points by band with a one-hour gap. Some MeerKAT visits overlap the earlier time span. Restore the estimated constant binary delay change to the plotted residual on each date. Remove a separate offset and linear drift within each visit, using the plotted errors. Compare the moving prediction to an unrestricted eleven-coefficient constant binary fit. Retain the existing 19.675 screen on the excess weighted sum of squares. Its nominal chi-square calibration is uncertain for a figure reconstructed from fitted residuals.

| Advance and geometry at 13.85 kpc | Passed earlier and later controls | Also passed the 30 visits |
|---|---:|---:|
| Alternating 2 | 17,511 | 2,523 |
| GR 2 | 17,391 | 2,451 |
| Alternating 4 | 32,295 | 10,969 |
| GR 4 | 32,284 | 10,852 |

[Across both distances and all five advances](../../../build/double-action/action-visits-result.json), 109,168 of 447,158 pass. **None passes with only a constant removed or when copies in the plot carry separate weight.** Allowing quadratic drift gives 278,000 passes. For the solution 4 example the alternating and GR scores are 19.767 and 19.797. Constant-only scores are 24.70 and 24.74, quadratic scores 16.68 and 16.69, repeated-marker scores 41.41 and 41.46. No visit was discarded. The best alternating solution 4 on the 13.85 kpc grid scores 15.96, yet still gives 20.07 with constant-only removal. It uses a different, uniform supported 13.5 km star selected after inspecting the visits.

[Predict each visit](influence.py) using the free binary coefficients trained on the other 29 visits. Keep the physical prediction fixed. Apply the same determinant correction to the free prediction. Among [223,316 eligible settings](../../../build/double-action/action-influence-result.json) on the 65-shape grid, only **71** beat the free fit in total score with linear drift. All are solution 4 at 13.85 kpc, including 18 alternating and 11 GR. There are zero with constant-only removal and 33,225 with quadratic removal. None wins on summed squared error alone. The solution 4 example wins 16 of 30 individual comparisons but loses in total by 3.63 for alternating and 3.66 for GR. Published calibration and within-visit phase fits use the target observations. This is a conditional sensitivity test. It gives no independent probability for a mechanism.

## The next data

Omitting S1 visits starting on 1 June 2023, 4 November 2023 and 17 March 2024 reduces the example score to 16.06, 16.31 and 16.39 respectively. Start with **17 March 2024**, when [MeerKAT at 01:33](https://pulsars.org.au/MeerTIME/J1757-1854/2024-03-17-01:33:45/4/) and [04:17 UTC](https://pulsars.org.au/MeerTIME/J1757-1854/2024-03-17-04:17:57/4/) preceded a Green Bank L-band visit. These are separate observing windows. Use the existing calibration to predict each channel at its own time and frequency. Check for a frequency-dependent delay and receiver offset before permitting an independent slope in each visit. The sensitivity is common to both advances. Resolve it before attributing the residual to new orbital physics.

The [Pulsar Portal catalogue](https://pulsars.org.au/fold/MeerTIME/J1757-1854/) lists [36 observations](meerkat.csv). Matching by band and overlap within 12 minutes of the plotted barycentric windows links 29 recordings to all 22 MeerKAT visits. [The guide](../../../build/pulse-transfer/J1757-downloads.html) lists every observation, including seven without a match. Keep those separate until source, quality, calibration and independence are verified. The [CSV](../../../build/pulse-transfer/J1757-visits.csv) includes eight approximate search windows for Green Bank VEGAS. This work uses the [MeerTime RelBin](https://arxiv.org/abs/2102.05160) catalogue via the Pulsar Portal (Bailes et al., in preparation). Observe the [data policy](https://pulsars.org.au/data-usage/) and [reprocessing and clock caveats](https://pulsars.org.au/data-disclaimer/).

As of 17 December 2026 the portal required login for downloads. Searches of Academic Torrents, Internet Archive, Zenodo, GitHub and DataCite located no verified complete nine-year timing release. The [six-year archive](https://doi.org/10.26185/647e84c9b6a9b) is already verified. A separate [CSIRO Parkes collection](https://doi.org/10.25919/affk-9n88) dated 28 April 2025 is later than the final plotted observation and lists restricted access until 30 March 2027. It could provide a subsequent check.

The [authors' availability statement](https://arxiv.org/pdf/2606.23926#page=14) offers further material on reasonable request. Obtain time-resolved subband ToAs, uncertainties, flags, both DDH parameter files, phase and dispersion jumps, templates, clock and exclusion records. Keep any portal reductions separate from the publication files. The guide contains a draft request. No message was sent.

## Replay

The [scheduler](https://scheduler.invalid/#studies) completed **545 jobs** including five reductions. The [manifest](studies.json) records the full revisions and evaluation IDs. The [digests](digests.json) pin the evaluations and input graphs.

| Study | ID | Revision prefix | Brain | D1 | D2 |
|---|---|---|---:|---:|---:|
| action-weighting | `98de74b153a54919b04f24b4efd8e129` | `2ffb6b7157` | 82 | 25 | 2 |
| action-forecast | `19a84a75249c41938cf73c4e0b7cbccb` | `f2e6e01b75` | 98 | 7 | 4 |
| action-composite | `693c4e3d19954cd58d8a194ccc028d63` | `3b79158e33` | 73 | 16 | 20 |
| action-visits | `32638110c4f74dd1af85602d6f21195c` | `b689edda31` | 91 | 12 | 6 |
| action-influence | `4c9c9eccea774c17865dd1eb34b1546e` | `6da83b73f1` | 93 | 9 | 7 |

First [prepare the archive](arrivals.md#reproduce-the-arrival-analysis) and [earlier operators](receivers.md#replay). Use the 7 October 2026 [preprint](https://arxiv.org/pdf/2606.23926v2) at `build/double-action/j.pdf`. [The source check](singha.py) verifies the SHA-256 before extraction. Use qpdf and the project PINT and numerical environments. The verification command reads the accepted studies and replays reductions.

~~~sh
python3 -S -m rip_queue.client studies
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
py=build/lunar-rotation/env/bin/python
timing=build/j0348-inclination/venv/bin/python
"$py" -B -m unittest synthesis.relativity.action.{test_weighting,test_forecast,test_graphic,test_schedule,test_recover,test_visits,test_influence}
"$timing" -B -m synthesis.relativity.action.cameron --moving --epochs
"$py" -B -m synthesis.relativity.action.weighting prepare
"$py" -B -m synthesis.relativity.action.forecast prepare
"$py" -B -m synthesis.relativity.action.graphic
"$timing" -B -m synthesis.relativity.action.ddgrid
"$py" -B -m synthesis.relativity.action.schedule
"$py" -B -m synthesis.relativity.action.recover
"$py" -B -m synthesis.relativity.action.visits prepare
"$py" -B -m synthesis.relativity.action.influence prepare
"$py" -B -m synthesis.relativity.action.verify
"$py" -B -m synthesis.relativity.action.download
build/contact-wave/env/bin/python -B -m synthesis.relativity.action.visit_plot
~~~

All 17 action studies verified against their pinned receipts. The 972 simulator tests, 82 targeted simulator checks and 90 relativity tests passed. Both measurement and parity suites still report discrepancies in both preparations. Their outputs are unchanged. This study adds a conditional comparison and grants no new parity credit.
