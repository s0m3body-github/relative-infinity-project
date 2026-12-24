# What the spatial moment predicts

24 December 2026 · [Analytical note](moment_response.md) · [Frozen predictions](moment_forecast.md) · [Run IDs and collection](runs.md#spatial-moments-and-clock-histories)

**The proposed second clock works.** Keeping the supplied angle 1.29877495384, each halving of the drive frequency suppresses the discrepancy by a factor approaching 16. The same calculation gives opposite signs for a static spatial perturbation and a uniform temporal drive. The proposed extrapolation of the cosmological residual fails even on a fixed observation interval. The local curvature prediction improves substantially when the field varies over many clock widths.

## Two ways of predicting the same clock reading

The original angles were indeed 0.60 and 0.85. Here each clock is the phase of the sum of its two matter components at the common centre, divided by its own unperturbed frequency. All harmonic responses are B minus A. Hold both charges fixed. First prescribe the log mass and disable scalar feedback. The [stationary calculation](moment_response.md) yields

\[
 I_2=\frac{\pi^2/3-a^2}{\sin a},\qquad
 K=\frac{\partial_Q I_2}{2\omega},\qquad
 \chi_B-\chi_A=(\nu^2-k^2)\,[K_B-K_A+O(\nu^2+k^2)] .
\]

The last step uses the exact change of null coordinates and the regular even, forced solution near zero frequency. The static source determines the temporal quadratic term. The fourth-order term still requires information about the dynamics.

| Quantity | Value |
|---|---:|
| Stationary \(K_A\) | −1.470586496597 |
| Stationary \(K_B\) | −0.997155447216 |
| Stationary \(K_B-K_A\) | +0.47343104938169 |
| Independent temporal coefficient from the linear equations | +0.47343104938161 |
| Independent spatial coefficient | −0.47343104938169 |

The [spectral comparison](moment_response_results.json) includes direct source quadrature at eight angles, the cosine transform at finite k and a Taylor recursion for the forced equations. The temporal coefficient changes by \(1.46\times10^{-13}\) with numerical order. At \(\nu=0.001\) the new bare temporal response is \(+4.73464993\times10^{-7}\). The [earlier frequency data](frequency_results.json) give \(+4.73464990\times10^{-7}\) without feedback and \(+4.72899176\times10^{-7}\) at the inferred coupling 0.003741800. The old rounded 0.473 motivated the calculation. The high-precision match applies to the bare problem.

| Temporal frequency | Wavenumber | Response per unit log-mass amplitude |
|---:|---:|---:|
| 0.001 | 0 | +4.734650 × 10⁻⁷ |
| 0 | 0.001 | −4.734288 × 10⁻⁷ |
| 0.001 | 0.001 | −5.55 × 10⁻¹⁶ |
| 0.01 | 0 | +4.768364 × 10⁻⁵ |
| 0 | 0.01 | −4.732020 × 10⁻⁵ |
| 0.01 | 0.005 | +3.575842 × 10⁻⁵ |
| 0.01 | 0.01 | +4.44 × 10⁻¹⁶ |
| 0.01 | 0.02 | −1.427751 × 10⁻⁴ |

The small diagonal residuals are below numerical resolution. Exact agreement on that diagonal follows from the transformation for the stated preparation.

## A prospective test using dissimilar clocks

The second solution of \(K(a)=K(0.60)\) is approximately 1.29877495383753. The [sweep](moment_response_results.json) used the supplied 1.29877495384 throughout. Its residual \(\Delta K\) is about \(-1.15\times10^{-11}\) from rounding. A nearby control at 1.30 has a temporal quadratic coefficient of −0.00571822. The supplied pair has a temporal fourth-order coefficient of +39.02501904 and a spatial fourth-order coefficient of +2.76041878.

| Frequency | Uniform temporal response | Previous response divided by this one |
|---:|---:|---:|
| 0.02000 | +6.319792 × 10⁻⁶ | |
| 0.01000 | +3.914239 × 10⁻⁷ | 16.146 |
| 0.00500 | +2.440893 × 10⁻⁸ | 16.036 |
| 0.00250 | +1.524699 × 10⁻⁹ | 16.009 |
| 0.00125 | +9.527878 × 10⁻¹¹ | 16.003 |

The unrounded equal-K pair loses its quadratic term analytically. The given decimal pair shows the predicted fourth-order range. At 0.0001 the direct subtraction is unresolved. The result concerns one derivative order and one pair. Its two bare frequencies are approximately 0.825336 and 0.268679.

## The finite-amplitude coordinate test

For the correctly transformed initial state and \(\ln m=A\cos(\nu t)\cos(\nu x)\), the continuum normalized central rate is exactly \(e^{A\cos(\nu t)}\) for either clock. The [direct evolution](null_clocks.md) independently steps the matter equations. At A = 0.2 and period 128, the common modulation reaches +22.14%. The peak differential error on meshes of 24, 48, 96 and 192 cells per unit falls through 273.13, 68.35, 17.09 and 4.27 ppm. Doubling the domain at 96 cells leaves the result at 17.09 ppm. At 192 cells the undriven discrepancy is 2.43 ppm. The matched pair has a larger finite-grid residual of 39.49 ppm at that resolution, also decreasing approximately fourfold with each refinement.

Starting the original pair from undeformed profiles at 96 cells gives a 6.27% discrepancy on the same drive. Scaling only by the central mass leaves about 140 ppm. The [control records](null_clocks_results.json) show why launch conditions and transient excitation matter. The exact solution gives no general theorem about relaxation.

## A scalar wave at the mechanical cancellation speed

The [earlier mechanical identity](scalar_speed.md) gives \(S/M=1\) at \(c_s=1/\sqrt2\) for a regular translating body at negligible pressure. This prediction concerns weak force divided by inertia. An energy-centre acceleration depends on the specified energy assignment. A motion measurement by exchanged signals requires its own test.

For the proposed gapless wave the leading discrepancy is indeed \(-\Delta K k^2/2\). At \(\nu=0.001,\ k=\sqrt2\,\nu\), the bare response is \(-4.73460\times10^{-7}\). Unequal K therefore excludes exact equality for every sufficiently long gapless wave at that speed.

The actual scalar has a restoring force. Its free dispersion is \(\nu^2=\Omega^2+c_s^2k^2\), with \(\Omega=(\pi/192)c_s/(1/2)\) when the static energy is held fixed. At the mechanical speed the two dispersions cross at \(k_\times=\pi/96\). The [incident-wave comparison](moment_response_results.json) uses the full linear equations at each wavenumber. Values are the in-phase B-minus-A response per unit incident mass amplitude on length 768.

| Wavenumber | Bare clocks | Clocks with feedback at 0.003741800 |
|---|---:|---:|
| \(k_\times/2\) | +1.99204 × 10⁻⁴ | +2.01154 × 10⁻⁴ |
| \(k_\times\) | +6.66 × 10⁻¹⁶ | +1.99861 × 10⁻⁶ |
| \(2k_\times\) | −9.03018 × 10⁻⁴ | −9.00860 × 10⁻⁴ |

At the crossing, shortening the domain to 384 gives +1.998613 × 10⁻⁶ with feedback. The quadrature at 768 is −1.14 × 10⁻¹². For the new matched pair the corresponding in-phase response with feedback is +2.51291 × 10⁻⁵. The equilibrium self-field changes the background and the clocks also scatter the perturbation. These examples rule out universal dynamic clock agreement at the tested mechanical setting. They leave other couplings and other field laws open.

## Why the negative spatial forecast failed

The [spatial experiment](spatial_history.md) stretches the recorded log mass while keeping the clocks at their intrinsic scale. It solves a fresh fixed-charge equilibrium at each source time. The instrument counts cycles with the same 64-fold time stretch as the old comparison. Each row retains its own signed extremum and the reading over the *same* original slow cycle 38. The local estimate uses \(\Delta K\,\sigma_{xx}/m^2\) in the fractional clock ratio, integrated and calibrated on the same protocol. The RMS error compares the entire local and equilibrium histories on the original autonomous cycle windows. All readings except the cycle number are in ppm.

| Spatial stretch | Forecast | Equilibrium peak | Cycle | Fixed cycle 38 | Local peak | RMS error |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | −193.50 | −193.501 | 38 | −193.501 | +653.190 | 86.257 |
| 2 | −48.38 | +54.568 | 142 | +10.043 | +163.298 | 11.539 |
| 4 | −12.09 | +28.300 | 138 | +21.318 | +40.824 | 1.264 |
| 8 | −3.02 | +9.158 | 138 | +7.754 | +10.206 | 0.1049 |
| 16 | −0.756 | +2.479 | 136 | +2.147 | +2.552 | 0.00728 |
| 32 | −0.189 | +0.633 | 136 | +0.551 | +0.638 | 0.00047 |

The sign reversal survives fixing the interval. The original profiles sample structure across their width, so their −193.5 ppm extremum is a poor estimate of the long-wavelength coefficient. The large-stretch data are consistent with an inverse-square decrease from the positive local curvature estimate. At 32× the peak changes by 0.0083 ppm under time resampling and 0.000021 ppm under mesh refinement. The remaining peak gap of about 0.005 ppm falls within that sampling sensitivity. These changes measure numerical sensitivity. They carry no statistical confidence level. [All signed histories, mesh and sampling controls](spatial_history_results.json)

## Follow-up evidence

The [time and space replay and pulse study](replay_findings.md) now give results through 16× for three meshes and through duration 1536 for the original pulse grid. The [next mathematical draft](extended_clocks.md) tests the complete spatial transform and a second cancellation direction. The following protocols distinguish the measurements.

* The [joint replay](joint_history.md) evolves the clocks with separate and simultaneous spatial and temporal stretches. It tests full histories, common observation windows and signal paths with an actual receiver. The frozen equilibrium table cannot establish the dynamic scaling or sustained autonomous expansion.
* The [duration sweep](pulse_duration.md) measures the elapsed **A minus B** phase in clock time, the older pulse convention. The [additional prediction](derivative_forecast.md) gives a positive bare contribution \(\Delta K B^2\int_0^1(f')^2du/T\) for sufficiently slow smooth pulses with negligible excitation. Compare it to the independent static contribution proportional to \(B^2T\), both amplitudes, silent controls and late slopes. No inference of permanent memory follows from a finite endpoint.

All of these tests concern a one-dimensional model. They do not establish GR/SR parity or an observed cosmological mechanism.
