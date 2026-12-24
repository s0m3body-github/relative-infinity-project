# Can the same physical pair explain the pulse clock and the orbit?

**17 December 2026 · [Three clock estimates and 30 radio visits](nine_year.md)** With one fixed state in polarization solution 4, we obtain **3587.771, 3586.275 and 3594.348 µs**. All three estimates pass their published bands. The timing residuals within visits give a narrow miss for both the alternating and GR advances. The result depends on how each visit's drift is modelled. [The next data](nine_year.md#the-next-data) include the two MeerKAT recordings of 17 March 2024 and the Green Bank visit later that day.

**17 December 2026 · [The same orbit on every date](tracks.md)** We carried one precessing spin and orbital history through 23,627 arrivals. In the solution 2 example the two timing procedures return **3589.27 and 3594.56 µs**. Simultaneous receivers share noise. Modelling it improves one receiver's prediction from the other in 40 of 42 visits. The GR advance gives essentially the same result. [Fitting higher spin derivatives while leaving out year three](receivers.md#why-year-three-matters) still fails the sky-motion check across all sampled histories.

**Initial fixed-epoch comparison.** We reproduced the earlier timing estimator on [23,627 real arrivals](arrivals.md). Its fixed zero deformation shifts the clock estimate by −1.0515 µs for each omitted ppm. The worked solution at 13.85 kpc gives **3588.11 µs for the earlier fit and 3594.55 µs for the later fit** with one underlying clock. The estimates pass by +0.61 and +0.44 quoted errors respectively. Calibration and overlapping observations limit this result.

The proposed moving interaction recovers the first relativistic orbital advance if the static work, finite travel time and two endpoint velocities are all included. In PSR J1757−1854 the observer's viewing geometry changes the apparent deformation enough to separate four polarization solutions into two pairs. The same separation occurs in the GR calculation. The data constrain the observation model more strongly than the higher-order force law.

[Derivation from the moving pair](derivation.md) · [J1757 and the two epochs](j1757.md) · [Earlier Double Pulsar data and conflict decisions](../double/evidence.md) · [Other transfer results](../transfer/completed.md)

![Joint clock and orbit constraints for J1757 and the two distance windows](../../../build/double-action/j1757.png)

## Test the force before using the advance to set the mass

For the Double Pulsar use the two [projected axes and ephemeris](../double/evidence.md) with their two-error allowances and the entire 0.01–2.90° merged tilt range. Convert the summed projected speed to orbital speed. With $a$ the fraction of total mass in A, $\eta=a(1-a)$, the leading excess angle per revolution in units of $2\pi$ is the following coefficient divided by squared reduced angular momentum. [Implementation](timing.py) · [Receipted calculation](../../../build/double-action/action-timing-result.json)

| Conservative change | Coefficient | Advance in degrees/year |
|---|---:|---:|
| Full relative-velocity exchange | $3$ | 16.8584–16.9756 |
| Instantaneous separation kernel | $3+\eta/2$ | 17.5599–17.6822 |
| Omit quadratic stationary work | $3.5$ | 19.6681–19.8049 |
| Remove velocity cross term | $3-8\eta$ | 5.6320–5.6728 |

The timing measurement is **16.899323 ± 0.000013°/yr**. Only the complete leading rule spans this reading. The corrections of order 0.0005°/yr seen below are small compared to the other three gaps. These comparisons test specific omissions at fixed remaining assumptions. They do not measure a unique speed of gravity or exclude every instantaneous model. The direct radial calculation independently checked the analytic expansion for 396 orbit choices. [Details](derivation.md#map-the-orbit-to-the-clock-used-by-the-observer)

## Then calibrate one orbit and predict the two timing observables together

Use the [previous TDB ephemeris and main targets](../double/README.md). Calibrate A's projected axis, periastron advance and logarithmic Shapiro shape on the overlapping timing bands. Keep B's projected axis, both signal ranges, clock delay, intrinsic orbital decay and two spin campaigns as checks. For each of 108 interior settings use all 128 corners of seven control intervals plus their designated central state. The seven quantities are axis, advance, log shape, period, eccentricity, angular current and transport. All shells use 32,768 radial steps. Interpolate inertia at the same A mass used in the orbit, checking four interleaved masses and repeating to a change below $10^{-11}$ in units of $10^{38}$ kg m².

Keep the reciprocal spin term and the leading radiative shear normalization from the [rotation calculation](../motion/rotation.md). A's spin loss now follows from $c^2\dot M=4\pi^2 I_A\nu\dot\nu$ and isotropic $\dot P_{\rm loss}=-2P\dot M/M$. Use $44.05406864196281$ Hz, measured $-3.4158071\times10^{-15}$ Hz/s and the same external fractional drift as for the binary. The observed intrinsic derivative includes this loss. The published additional wave correction of $-0.0000175$ in units of $10^{-12}$ is a separate sensitivity.

[Kramer et al., Table IV and Figure 9](https://arxiv.org/pdf/2112.06795#page=26) give both $\delta_\theta=13\pm13$ ppm and $\gamma=384.045\pm0.094$ µs. Their grid varies the pair together, refitting other quantities. The older marginal score remains available. The [vector extraction](figure.py) also gives the following horizontal sections of the reported joint contours.

| Apparent deformation | 68.3% interval for γ in µs | 95.4% interval for γ in µs |
|---|---:|---:|
| 12.60889 ppm | 383.9693–384.1843 | 383.8988–384.2547 |
| 0 ppm | 384.0658–384.2090 | 383.9782–384.2966 |

A prediction near 383.996 µs falls inside the inner contour at the calculated deformation. Forcing zero moves that prediction outside the inner contour while leaving it inside the outer one. Allow 1.5 plotting units on either axis (0.003125 µs and 0.382 ppm) by shrinking each section over the full vertical strip. All four higher-order branches stay inside even the inner section. The main count requires the shrunken 95.4% joint section and the original two-error tests for the other quantities. This combination has no calibrated global confidence level. It does not reconstruct the full timing covariance.

| Same supported smooth 12 km star | Second-order advance in °/yr | Clock in µs | Intrinsic decay in $10^{-12}$ | Main passes / 13,932 | With extra wave term |
|---|---:|---:|---:|---:|---:|
| Alternating | 0.00047624 | 383.996192 | −1.2477804 | 13,932 | 13,932 |
| Exponential | 0.00050096 | 383.996003 | −1.2477759 | 13,932 | 13,932 |
| Dressed | 0.00048541 | 383.996122 | −1.2477787 | 13,932 | 13,932 |
| GR advance | 0.00043920 | 383.996476 | −1.2477871 | 13,932 | 13,932 |
| Leading advance and spin only | 0 | 383.999842 | −1.2478671 | 13,703 | 12,880 |

The first three numerical columns show one example. Counts cover every interior and calibration. The alternating example predicts 5.074016°/yr for B. Signed residuals in quoted errors are +0.084 for B's axis, −0.510 and −0.732 for the two ranges, −0.519 for the marginal clock, −0.360 for decay, −0.253 and +0.461 for the two spin campaigns. Its iterative spin residual is **−2.450**. No branch passes the tighter iterative spin comparison across any of the sampled states. The [hierarchical and iterative analyses](../double/evidence.md#spin-measurements-and-the-eclipse-conflict) reuse eclipses. Retain the former as primary and the latter as adverse.

Removing both log shapes leaves an upper tilt edge of 1.9223–1.9463° among the higher-order models using the new unpadded joint section. It spans 1.9057–1.9299° with inward plotting tolerance and 1.9387–1.9626° outward. Rickett's central 1.9° now fits this reduced test. The original 1.84814–1.87142° edge from the separate marginal criterion remains a regression. The change comes from the statistic used. It supplies no justification to discard the original geometry conflict.

## What remains open

The [second binary comparison](j1757.md) favours spin solutions 2 and 4 for both the candidate and the reference. The earlier central shape allows examples across the two epochs. The later central shape and all three central dispersion distances are adverse controls. The orbital calibration, observer mapping, conservative spin terms and wave loss share assumptions with the standard calculation. The local rule has yet to derive its nonlinear moving work, freely propagating shear and material source together. Reproducing these timing projections supplies no evidence for a uniquely observable absolute frame.

For the next theoretical test derive the energy dependence of $F_2$ and the comparable-mass part of $F_3$ from an actual local exchange. The four choices in the [derivation](derivation.md) give explicit targets. The [time series](tracks.md) now links the earlier timing estimator to the predicted spin and orbit. The next measurement test needs an external calibration of the slow spin terms and frequency-dependent templates. Preserve the [pending GR/SR register](../double/README.md) including the Brown calibration of J0651.

## Reproduction and handoff

The [shared scheduler](https://scheduler.invalid/#studies) completed the first five studies below and [seven further studies](receivers.md#replay). Full study IDs, evaluation jobs and 40-character pinned revisions are recorded in [studies.json](studies.json). [Evaluation digests](digests.json) · [Two reproduced Double Pulsar studies](../double/handoff.md)

| Study | ID | Commit | Brain | D1 | D2 |
|---|---|---|---:|---:|---:|
| Radial action | `1f5331df0a9249adaea4fb40ce6c2f80` | `caf0df8b27` | 40 | 5 | 0 |
| Paired timing | `8feaebc3c4cf4e27807769bdd2689bed` | `0e73ffe92f` | 97 | 8 | 4 |
| J1757 | `50796ca417ad4bf9b6fc7eed22edcf20` | `0b3fbb580b` | 347 | 40 | 46 |
| Epoch transfer | `21d6f54a923e44cbaf7a596fdc53090f` | `e1b691e319` | 85 | 12 | 12 |
| Six-year archive | `da26763f6a144fd59a8e0c56a7748159` | `cc32d01aed` | 93 | 8 | 8 |

From the repository root use the existing numerical environments. To rebuild the timing profiles see the [archive replay](arrivals.md#reproduce-the-arrival-analysis). The verifier checks digests, pinned revisions, graph edges and inputs, then reconstructs each evaluation. The radial leaf contains one list of nine orbits. Its exception in the [reader](../parity/verify.py) forbids undeclared parents. For optional figure extraction save the PDFs linked above and in [J1757](j1757.md) to `build/double-parity/kramer.pdf` and `build/double-action/j.pdf`. Poppler and the paper digests are required only to re-extract the checked-in vertices.

~~~sh
python3 -S -m rip_queue.client studies
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
py=build/lunar-rotation/env/bin/python
"$py" -B -m unittest synthesis.relativity.action.{test_radial,test_timing,test_eccentric,test_epochs,test_verify,test_arrivals}
"$py" -B -m synthesis.relativity.action.verify
MPLCONFIGDIR="$PWD/build/double-action/cache" build/contact-wave/env/bin/python -B -m synthesis.relativity.action.plot
"$py" -B -m synthesis.relativity.action.figure
"$py" -B -m synthesis.relativity.action.singha
~~~

All 972 simulator tests passed, along with 73 targeted simulator tests and 59 research checks. The two complete measurement and parity replays exit 1 with unchanged output for both preparations. No parity credit changed.
