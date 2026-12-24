# What survives calibration and a longer signal path?

24 December 2026 · [Fixed predictions](common_scale_forecast.md) · [Study IDs and evidence](runs.md#common-scale-and-matter-release) · [Paper I](extended_clocks.md) · [Paper II](reciprocal_geometry.md)

**An imposed scale can give exact clock and mechanical agreement in the isolated model.** Coupling the scalar potential to the same external scale as matter preserves calibrated frequency ratios. At equal propagation speeds it also gives passive charge equal to inertia. The unforced model has a different result. With the scalar initially at its minimum, matter decreased the early radar reading relative to the source-off control in all 16 comparisons. Neither result closes a measured GR/SR discrepancy.

## 1. The two 128× experiments

A prescribed space and time replay and a stationary self-field calculation measure different quantities. The first uses a phase change on common emission windows. The second compares stationary frequency ratios at two external environments. The original pair is \(a=0.60,0.85\), the matched pair \(0.60,1.29877495384\). All calculations preserve the supplied rounded angle. The [analytic theorem](analytic_response.md) instead requires exact matching.

| Reading at 128× | Frozen estimate | Returned value | Independent control |
|---|---:|---:|---:|
| Ordinary prescribed RMS, ppm | 0.00683, earlier 0.00709 | 0.00694536 | 0.00692202, doubled detector length |
| Early radar growth, matched path | +2.11778% | +2.11777926% | +2.11775312%, changed source resolution |
| Old probe, ordinary shared log-ratio change | +7.73 × 10⁻¹² | +7.73834 × 10⁻¹² | +7.73829 × 10⁻¹², doubled ring |
| Old probe, matched shared log-ratio change | −1.33 × 10⁻¹⁴ | −1.32524 × 10⁻¹⁴ | −1.32524 × 10⁻¹⁴, doubled ring |

The prescribed field and the paths were stretched together. The clock solver occupies a periodic neighbourhood of length 96, while signal transport uses the prescribed long path with an ideal relay. The 128× ordinary RMS is close to the forecast, with a higher central value. The change of the complete signed history on doubling the region is 0.00008488 ppm RMS. This is a sensitivity test. There is no statistical confidence interval for the extrapolation. The separate [whole-ring calculation](signed_full.json) at 32× gives 0.108817 ppm, extrapolation difference 0.004740 ppm, and [radar growth](history_limits_full.json) +2.117743%. The 16× to 32× scaled histories have normalized inner product 0.99747 and relative distance 0.0807. The 32× forecast was 0.1135 ppm. The whole-ring apparatus remains the primary check where both are available.

![Whole-ring signed histories through stretch 32](signed_full.svg)

The original [stationary endpoint subtraction](common_probe_results.json) at order 320 gave −1.40968 and −1.33561 in units of \(10^{-14}\) at lengths \(384s,768s\). The [derivative calculation](scale_derivative.md) removes a common dilation before the two frequency responses are subtracted and integrates from b = 0 to 0.1. On the first ring it gives \(-1.3252419\times10^{-14}\) at spectral order 288. The last order and quadrature changes are \(1.20\times10^{-21}\) and \(7.09\times10^{-23}\). Evaluating the scalar difference directly instead of integrating its gradient changes the result by \(1.42\times10^{-19}\). These are method comparisons, with no rigorous roundoff guarantee. At 64× the same [calculation](scale_derivative_results.json) gives \(+3.09051\times10^{-11}\) and \(-1.05921\times10^{-13}\). The suppression is close to factors four and eight on the two pairs. This static cubic behaviour has its own [shared-source explanation](shared_shift.md).

## 2. A signed test of the apparent cubic power in the moving clocks

For each of 29 calibrated intervals form \(R_s=16D_{2s}-D_s\) before taking a norm. This annihilates an \(s^{-4}\) contribution on a common history. If the remainder is a single \(s^{-j}\) history, \(R_s=2^j R_{2s}\). Both the norm ratio and the normalized inner product must agree, with the latter tending to +1. A pure fourth-order response can leave almost zero to test.

| s | Ordinary norm ratio | Ordinary cosine | Matched norm ratio | Matched cosine | Matched opposite signs |
|---:|---:|---:|---:|---:|---:|
| 8 | 4.392 | +0.9840 | 6.943 | −0.5570 | 17 |
| 16 | 3.876 | +0.9963 | 7.991 | −0.0452 | 16 |
| 32 | 3.925 | +0.9991 | 7.006 | −0.4686 | 17 |

For the ordinary pair the relative error \(\|R_s-4R_{2s}\|/\|R_s\|\) falls from 0.193 to 0.046. The corresponding \(s^2\) scaled RMSs at stretches 16, 32, 64 and 128 are 115.86, 110.36, 111.80 and 113.79 ppm. The signed data support a leading second-order ordinary history.

![Ordinary phase comparisons scaled by the square of stretch](scale_complete_ordinary.svg)

For the matched pair the near-eight ratio at s = 16 accompanies almost orthogonal histories. Doubling detector length gives ratios 8.50, 11.84 and 5.85 with negative cosines. The 128× matched signal is 0.00007865 ppm RMS, and the change on doubling the region is 0.00008460 ppm RMS. Increasing the filter strength changes it by 0.00006468 ppm. The [full controls](scale_complete.json) leave the leading power unresolved. A cubic interpretation of this dynamical replay is unsupported. Neither a smooth fourth-order response nor its contamination by preparation and returning waves has been isolated.

![Matched phase comparisons scaled by the fourth power of stretch](scale_complete_matched.svg)

The original source was explicitly symmetrized. A separate [reflection test](signed_residual.md) reverses the unsymmetrized field, swaps propagation directions and exchanges the detectors. With an added odd perturbation, matched clocks at 96 cells per unit show a peak relative difference of 0.2604 before exchanging the detectors and zero after exchange. This checks the handedness of the two-port stepper. It leaves even boundary returns and the different filtered replay algorithm open. The [signed records](signed_residual_results.json) retain the 4, 8 and 64 comparisons.

## 3. Which part of the reciprocal theory succeeds?

The [second paper](reciprocal_geometry.md) derives the fixed-ring pressure correction, the scaling of the passive potential term and a finite time-dependent transformation of the full system. The most dissimilar strong pair keeps intrinsic log distortions of about −0.00010 and −0.01250. Changing the environment together with the scalar restoring scale removes the pair's relative drift on the isolated branch. Changing speed alone leaves \(S/M=0.86894\) for the original probe in this example. Changing only the probe leaves 0.89348 at the earlier speed. With both changes the extrapolated value is 0.99999999998. This demonstrates how a change of **what the environment couples to** alters a mechanical observation without changing the zero-probe equilibria.

With no external probe, the periodic mean equation predicts negative initial acceleration of the mean field for the resting positive sources. In the [four preparations](zero_echo.md), unit speed and ring length 48, the ordinary pair's early matter contribution is −0.17933 percentage points. The displaced field with no feedback gives +5.91444% growth, the displaced field with feedback +5.71063%. A prepared equilibrium gives zero within numerical resolution. The later matter contribution is positive on this interval. A claim of prolonged expansion would require a longer unforced record, an account of its initial state and a mechanism sourcing the full passive environmental coupling.

### A distant source gives a different answer

The [distant-source experiment](remote_source.md) probes the existing scalar equation at zero external scale. At strong load and 128× range, the 0.40 and 1.29877495384 clocks in separate bodies have log-frequency responses 0.904840 and 0.813222 per unit empty-centre field. Together their responses are 0.76893921 and 0.76893940. The [passive charge divided by inertia](remote_source_results.json) is 0.950044 and 0.896991 separately, and 0.869379 for the pair. The imposed common scale gives unity within \(2\times10^{-10}\) in these cases. The [line calculation](reciprocal_geometry.md#an-obstruction-on-the-line-without-a-core-profile-ansatz) identifies a finite reservoir of scalar potential energy which the distant probe fails to couple to in the same way. These are stationary energy derivatives. Reflection symmetry gives zero net force at the centre.

## 4. Data quality and parity

The [failed timestamp join](scale_strict_error.json) is retained. The [replacement](scale_complete.json) preserves measured increments and records the conditional alignment bound in the [detector protocol](scale_replay.md). The [corrected verification](scale_complete_check.json) has five tests without flags. The older whole-ring constant-ratio check and [validated comparison](history_validation_full.json) remain distinct. The latter has eight tests without flags. The first [mean-acceleration test](zero_mean_test_first.json) incorrectly compared a finite-step velocity quotient directly with instantaneous acceleration at a tolerance of \(10^{-13}\). Requiring second-order refinement and applying the original tolerance to the extrapolated quotient leaves a maximum error \(3.81\times10^{-14}\) across the resting matter cases. The [long-domain recovery](probe_range.md) retains all 18 original solver failures.

The [project regression](common_regression.json) passed all 980 unit tests. Both preparations retain 132 joint passes, 83 joint gaps, **33 cases where only the calibrated reference passes**, and 13 where only the project option passes among 261 cases. There are 52 open component targets. These mathematical and numerical studies introduce no new empirical passes.
