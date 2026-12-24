# Can one instrument predict the fluctuations in the other?

**Yes, conditional on the published timing reduction.** The Green Bank recordings independently motivate an observer correction. They also reveal a sensitivity to the way the pulsar's slow spin drift is fitted. This distinction matters for the [common-orbit test](tracks.md).

[Cameron et al., sections 2 and 4](https://academic.oup.com/mnras/article/523/4/5064/7199784) describe two years of simultaneous GUPPI and VEGAS operation. They kept up to four 200 MHz subbands of the Green Bank signal, with separate template offsets and empirical error factors. Parkes used a combined band. [The later analysis](https://arxiv.org/pdf/2606.23926#page=6) adds data, a separate noise calibration, frequency-dependent offsets and higher spin derivatives. The [archived six-year release](https://doi.org/10.26185/647e84c9b6a9b) permits a direct check on the earlier recordings.

## Shared telescope noise

Group arrivals in a given band with gaps below one second. For each instrument form the inverse-variance weighted mean residual divided by its nominal error, using the unrestricted six-year constant fit. The [observed correlations](overlap.json) are +0.788 in L band (217 matched integrations) and +0.872 in S band (575). Removing the session mean leaves +0.772 and +0.859. Shifting the second series by one integration within sessions gives −0.032 and +0.162. These are associations in the recorded fluctuations. They do not distinguish sky, propagation, pulse jitter and receiver contributions.

The [covariance model](covariance.py) uses one common random signal per matched subband plus independent receiver noise. Cluster exposures in each band by gaps of at most one hour. Infer each duration from the smaller of the session median spacing and the adjacent spacings for that instrument. The release gives midpoints without full gate lengths. Group by nominal 200 MHz channel using the dispersion response and check that each sample is assigned exactly once. Within one instrument the constructed intervals have disjoint interiors. For intervals $I_i,J_j$ in different instruments use

$$
H_{ij}=\frac{|I_i\cap J_j|}{\sqrt{|I_i|\,|J_j|}},\qquad
V=\begin{pmatrix}1&\rho H\\\rho H^\mathsf T&1\end{pmatrix}
$$

in formal error units, with identity diagonal blocks. The rectangular matrix is the overlap of two orthonormal interval bases. Its norm is at most one, so $|\rho|<1$ gives a positive definite covariance. Cholesky whitening acts on residuals and every model column. We verify no deletion splits a covariance block. This idealizes the passbands, retains the original error factors and neglects correlations between distinct subbands and sessions.

Estimate $\rho$ from first differences of consecutive same-channel matched residuals within a session. Require centres within 1 s and normalized overlap above 0.95. Exclude the session being predicted from this estimate. [Calibration record](covariance.json)

| Band | Matched channels | Differences | Sessions supplying differences | Pooled correlation | Range leaving one session out |
|---|---:|---:|---:|---:|---:|
| L | 797 | 765 | 5 | 0.764 | 0.748–0.791 |
| S | 2,219 | 2,175 | 9 | 0.872 | 0.868–0.876 |

For each subband project out a constant and linear trend in time separately from the two standardized released residual series. Call the two resulting vectors $a,b$ and the projected cross covariance $K$. With Gaussian noise the forecast for $b$ given $a$ has mean $K^\mathsf T a$ and covariance $1-K^\mathsf T K$. Compare twice its log density, including the determinant, with independence. The gain is symmetric under exchange of instruments. The [predictor](predict.py) uses the archived timing residual and never evaluates a candidate force law.

| Twice log density gain | L, 19 visits | S, 23 visits |
|---|---:|---:|
| Inferred full duration | +1561.8 | +5122.8 |
| Three-quarter duration | +1514.1 | +4971.6 |
| Half duration | +1438.6 | +4819.0 |
| Common correlation 0.50 | +1091.4 | +2835.9 |
| Common correlation 0.90 | +1149.7 | +5064.8 |
| Reverse time order in the second stream | −2155.3 | −14073.8 |

The full-duration prediction improves the score for 18/19 L visits and 22/23 S visits. Reversing the second series improves none. [All visit scores](predict.json) include both adverse visits and the control before trend removal. The common ephemeris, original error factors and residual fit reuse observations, and adjacent differences are correlated. A held visit was excluded only from the correlation estimate. These scores compare working noise descriptions. They cannot be read as independent evidence ratios for gravity laws.

## Which timing comparisons survive?

Use the one calibration from [the main series](tracks.md#what-was-held-fixed) in every variant. Report the score of the same solution 2 example. The largest disagreement occurs when the timing fit omits year three.

| Observation model | All | Omit year 2 | Omit year 5 | Omit year 3 | Worst of nine |
|---|---:|---:|---:|---:|---:|
| Original independent weights | 7.44 | 24.58 | 24.74 | 9.08 | 24.74 |
| GUPPI for simultaneous exposures | 4.84 | 11.54 | 17.58 | 8.74 | 17.58 |
| VEGAS for simultaneous exposures | 5.52 | 13.84 | 18.89 | 7.84 | 18.89 |
| Half weight for both simultaneous streams | 5.06 | 12.57 | 17.65 | 8.25 | 17.65 |
| Shared noise, full duration | 7.11 | 20.53 | 14.18 | 8.87 | 20.53 |
| Shared noise with instrument dispersion offsets | 6.64 | 15.12 | 13.70 | 10.06 | 18.56 |
| Shared noise with published spin and dispersion trends | 14.35 | 8.55 | 6.89 | 31.30 | 31.30 |
| Shared noise with freely fitted trends | 11.55 | 23.98 | 11.14 | 48.20 | 48.20 |

The original, single-instrument and half-weight controls remain separate. Keeping only one backend throughout sessions with any overlap can remove unique portions of integrations or whole unmatched exposures. The corresponding worst scores are 24.78 for GUPPI and 25.11 for VEGAS. Half weight for both throughout such sessions gives 18.48. The primary shared covariance retains every arrival.

The following [grid counts](../../../build/double-action/action-shared-result.json) use 108 interiors × 9 polarization offsets × 129 shapes per advance, geometry and distance. Each column adds requirements. The earlier comparison uses all twelve printed values, the later comparison uses the [same orbit and timing criteria](tracks.md), and the shared column requires all nine reductions at nominal overlap. The sensitivity column additionally requires the shorter durations, both fixed correlations, fitted instrument dispersion offsets, each simultaneous backend separately and both half-weight tests. These particular subsets were examined after seeing the original failures. Counts describe feasibility in this grid.

| Advance and geometry at 13.85 kpc | Later | With earlier twelve | With shared noise | With sensitivity checks |
|---|---:|---:|---:|---:|
| Alternating 2 | 43,632 | 38,131 | 36,095 | 35,935 |
| Alternating 4 | 43,591 | 43,591 | 40,289 | 36,548 |
| GR 2 | 43,595 | 38,130 | 36,082 | 35,913 |
| GR 4 | 43,627 | 43,627 | 40,270 | 36,431 |

All 108 interiors have examples in the last column for each row. At 8.50 kpc the four final counts are 36,143, 37,265, 36,095 and 37,131 respectively. Geometries 1 and 3 still fail. **No candidate passes every variant** across either distance and all five advances. The broad single-backend omissions and higher spin controls remain adverse. Do not assign new parity credit.

## Why year three matters

[Singha et al., Table 2](https://arxiv.org/pdf/2606.23926#page=5) gives $F_2,F_3,F_4$ of $-4.1(16)\,10^{-27}$, $-1.07(6)\,10^{-33}$ and $-1.68(9)\,10^{-41}$ in Hz per second to the respective powers. [Channels](channels.py) recovers emission seconds from the ratio of spin derivatives in the design, references MJD 60000.104420185 and adds $-\sum F_j t^{j+1}/[(j+1)!\nu]$. Use the same epoch for dispersion as a sensitivity assumption. The published first and second dispersion derivatives are −0.0168(4) and −0.0053(1) in pc cm⁻³ per year and year². Apply the linear and half-quadratic terms to the measured dispersion column. Eleven instrument groups with over 1% variation in that column get separate dispersion offsets. This approximates the later setup. The [follow-up analysis](nine_year.md#which-timing-corrections-predict-omitted-years) recovered the white-noise settings of all fifteen earlier instrument groups from Table A1. The exact offset definitions and epoch choices remain open.

An [additional check](overlap.py) removes one common delay from each of 5,894 multichannel integrations. With a separate constant dispersion per backend and band the 23,138 retained channel readings give squared residuals 15,692.45 with zero trend, 15,741.45 with the printed trend and 15,660.14 with two free terms. The fitted derivatives are +0.00727 and +0.00106, with session-clustered sensitivities 0.00481 and 0.00149 from 46 groups of visits. These are extrapolated coefficients referenced **after** the six-year series. GUPPI and VEGAS cover different dates and give different slopes. Trends can absorb profile evolution. Preserve the printed trend as a separate transfer test. This calculation alone cannot adjudicate the later fit.

The [bound](motion.py) asks how much the omission of year three (MJD 58135.5 to 58500.75, upper endpoint excluded) can be repaired even with twelve arbitrary constant timing shifts including declination drift. For each beam history let $b$ be the score with all thirteen controls free, $\hat\mu$ the fitted proper motion in right ascension and $s$ its linear least-squares error. The minimum score under the later constraint $-4.46\pm0.08$ mas/year is exactly

$$
b+\left[\max(0,|\hat\mu+4.46|-0.08)/s\right]^2.
$$

This is a lower bound for any further coupling of the constant controls at that fixed history. We used 108 interiors, five advances, four polarization solutions, all 16 corners and the centre of the later period, eccentricity, advance and projected-axis box, nine spin choices and 65 shapes. The 21,481,200 histories include ones already disfavoured by other observations.

| Free spin terms through | Minimum attainable score range | Histories above 22.362 |
|---|---:|---:|
| First derivative | −1.56 to 0.48 | 0 |
| Second derivative | 0.72 to 2.79 | 0 |
| Third derivative | 50.45 to 52.62 | 21,481,200 |
| Fourth derivative | 24.37 to 26.52 | 21,481,200 |

Each row uses the same shared-noise covariance, fitted dispersion derivatives and instrument dispersion offsets. The baseline changes with the permitted spin terms. Adding fit parameters can improve the unrestricted reference more than the constrained fit. With fourth derivative included the minimum relaxation of the RA limit ranges from 2.83 to 3.75 times the later quoted error, measured from its centre. With independent weights the minimum score is still 23.50. With all years included the corresponding bound ranges from −1.54 to −0.01. Fixing both trends at the printed centres gives 13.63 to 16.14 on the deletion. A low bound is a necessary check and supplies no common solution on its own.

This is a conditional incompatibility in a deletion experiment. This refit reuses the existing measurements. The grid does not certify intermediate histories or nonlinear timing response. The most useful next data are the [later time records and noise conventions](https://arxiv.org/pdf/2606.23926#page=14). The next comparison should set the slow spin terms from data outside the earlier series, carry their covariance through the earlier observations, and fit frequency-dependent template evolution on simultaneous bands. Record a true withheld forecast before recalibrating. No external request has been sent.

## Replay

The [scheduler](https://scheduler.invalid/#studies) completed 763 jobs across these seven studies, including seven reductions. The [manifest](studies.json) records the full pinned revisions and evaluation IDs. The [digests](digests.json) pin the evaluations and their input graphs.

| Study | ID | Revision prefix | Brain | D1 | D2 |
|---|---|---|---:|---:|---:|
| action-beam | `dc66a0ca4dc74e7b9f53ab3f1bbef356` | `e9591fd81d` | 87 | 11 | 11 |
| action-tied | `4e8016a6ef3149489acf37ed9c7742d8` | `3a61277ae8` | 89 | 12 | 8 |
| action-refit | `98742d348b904aa08376b8da1b5863d5` | `45d4284056` | 96 | 11 | 2 |
| action-chromatic | `4e6efc55915e452e8d007330a42b015d` | `850096aa14` | 85 | 24 | 0 |
| action-paired | `1092b392b1c44915a70a3e3d1dd12b63` | `be573fa668` | 82 | 17 | 10 |
| action-shared | `5ba2215c9d0647ffad5bce966ae6b4db` | `9ae2cce404` | 94 | 6 | 9 |
| action-motion | `914e109c81f945eca9bd782d7eee9616` | `245bd92e3d` | 99 | 10 | 0 |

From the repository root, first [prepare the archive](arrivals.md#reproduce-the-arrival-analysis) including the A0 and B0 columns. The stored compressed operators allow the numerical tests without fetching the archive. Replaying all reductions needs access to the shared scheduler or the local cached receipts.

~~~sh
python3 -S -m rip_queue.client studies
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
py=build/lunar-rotation/env/bin/python
build/j0348-inclination/venv/bin/python -B -m synthesis.relativity.action.cameron --moving
"$py" -B -m unittest synthesis.relativity.action.{test_radial,test_timing,test_eccentric,test_epochs,test_verify,test_arrivals,test_beam,test_tracks,test_channels,test_overlap,test_covariance,test_motion}
for module in tracks channels overlap covariance predict
do
    "$py" -B -m synthesis.relativity.action."$module"
done
"$py" -B -m synthesis.relativity.action.motion prepare
"$py" -B -m synthesis.relativity.action.verify
MPLCONFIGDIR="$PWD/build/double-action/cache" build/contact-wave/env/bin/python -B -m synthesis.relativity.action.diagnostic
~~~

All twelve studies in this directory passed the pinned receipt and reduction replay. The 79 research tests include the earlier binary and observer comparisons. All 972 simulator tests and 82 targeted simulator tests passed. Both measurement and parity preparations still exit 1 with unchanged outputs.
