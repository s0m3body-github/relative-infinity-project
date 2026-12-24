# What the binding experiment explains

24 December 2026 · [Derivation](binding.md) · [381-job comparison](binding_results.json) · [Independent review](binding_review_results.json) · [Reproduction](runs.md#collect-the-binding-comparison)

**The same stored field energy explains both stationary response differences. The clocks can agree much more closely than the two bodies do.** At the primary setting, placing the two clocks in a common scalar field reduces the change in their ratio by a factor of 73.6 compared with testing the two clocks in isolation. A common response largely cancels when a receiver divides the two frequencies.

## What was predicted and what was checked

The two charges are 2.4 and 3.4. The primary comparison holds g/c constant, sets the scalar susceptibility to 0.5 and uses a periodic length of 128. The external parameter b is a small uniform offset in the matter Hamiltonian. Every entry in the first table is a dimensionless slope per unit b at zero. The energy comparison uses the first body minus the second. Clock slopes use the second over the first. The two comparison routes use the same stationary equations and solver, varying different inputs.

| Reading | From stored energy and charge changes | From varying b | Signed difference |
|---|---:|---:|---:|
| Difference in log energy response of isolated bodies | −0.003252955513 | −0.003252955477 | −3.56 × 10⁻¹¹ |
| Log frequency ratio, bodies prepared separately | +0.006861718701 | +0.006861726104 | −7.40 × 10⁻⁹ |
| Log frequency ratio, both clocks in the same field | +0.000093232327 | +0.000093232826 | −4.99 × 10⁻¹⁰ |

The two charge steps 0.004 and 0.002 give shared-clock contrasts +0.00009322959 and +0.00009323164 before extrapolation. The corresponding coarse and fine background comparisons give +0.00009323009 and +0.00009323283. Both methods resolve the small positive response. The two individual shared clock slopes from the charge calculation are 1.04455624 and 1.04464948. Their individual deviations from the fine background calculations are about −3.78 × 10⁻⁷ each. Thus the precision of the difference benefits from cancellation of shared numerical error as well as common physical response.

All 380 input packets and the comparison completed on [Brain, D1 and D2](binding_assignments.csv). The three original checks and the four review checks passed. The largest absolute energy balance error was 3.84 × 10⁻¹² or less. The largest error in retrieving a frequency from the charge derivative of energy was below 2.21 × 10⁻¹¹. Across 20 settings there were no sign disagreements in the three stationary comparisons. Maximum absolute discrepancies were 6.22 × 10⁻⁸ for the energy contrast, 5.02 × 10⁻⁷ for separate clocks and 5.38 × 10⁻⁷ for shared clocks. The original automated flags concerned solver checks and identities. The [review](binding_review.py) also scores the response differences directly.

## Why the same correction has different consequences

On a smooth equilibrium branch write \(C=\partial_b\ln E\). At b = 0 and constant g/c, \(C=1+D/E\) with \(D=2G-LP\), where G is the scalar gradient energy and P the constant longitudinal stress. The stationary relation \(\omega_i=\partial_{Q_i}E\) gives the exact identity

\[
 \partial_b\ln\omega_i
 = C + \frac{E}{\omega_i}\,\partial_{Q_i}C,\qquad
 \partial_b\ln\frac{\omega_2}{\omega_1}
 = E\left(\frac{\partial_{Q_2}C}{\omega_2}
          -\frac{\partial_{Q_1}C}{\omega_1}\right).
\]

The first term cancels for clocks on the same branch at the same preparation. A ratio measures **how the response changes when one charge is varied**. The body comparison samples the response itself in two separate preparations. These tests are related but inequivalent. Even exact agreement of a pair of clock slopes at a particular input would leave open whether the separated bodies have the same energy response.

## Could the ring be causing the effect?

At fixed original load with constant g/c the pressure contribution falls rapidly as the periodic images recede. The gradient contribution remains.

| Length | Gradient contribution | Pressure contribution | Total energy contrast | Shared clock slope |
|---:|---:|---:|---:|---:|
| 64 | −0.00194831 | −0.00209861 | −0.00404692 | +0.000111904 |
| 128 | −0.00284543 | −0.00040752 | −0.00325296 | +0.000093232 |
| 192 | −0.00309433 | −0.00007324 | −0.00316757 | +0.000091303 |
| 256 | −0.00314524 | −0.00001199 | −0.00315722 | +0.000091070 |
| 384 | −0.00315552 | −0.00000027 | −0.00315579 | +0.000091038 |

The pressure fraction falls from 51.9% to 0.00864%. Simple removal of the pressure term cannot restore universality. The largest ring is a finite test, without an infinite-volume error bound.

## How well does the stationary calculation predict motion?

The earlier [gradient experiment](dressed.md) evolves the field and the substituted body for 24 time units. At the primary setting the measured normalized impulse contrast for matter plus the sourced scalar is −0.003251396337. The prediction differs by −0.000001559176, within the final grid change of 0.000003919974. The energy and charge centroids also shift unequally. The impulse is normalized by total initial rest energy. The model has matter and scalar signals travelling at different speeds, so equating that energy with inertial mass requires additional justification.

There are 11 matched weak-gradient comparisons. Five differences exceed one last grid change, comprising all four η = 1 cases and the η = 0.5 case. The largest is 2.95 changes at η = 1, load 1 and length 128. None exceeds the earlier four-change resolution criterion. The four constant-coupling cases are all below one change. The grid comparisons indicate numerical sensitivity and give no statistical confidence interval. A finite-duration force law does not follow exactly from a stationary derivative.

## A check on the small clock signal

Write \(\lambda=\kappa/\Omega^2\). At constant g/c and small load the field is \(h=\lambda f+O(\lambda^2)\). The scalar equation gives
\[
  (\Omega^2-c_s^2\partial_x^2)f=-\Omega^2 B_0,
\]
where \(B_0\) is the source built from the unperturbed profiles. With negligible matter tails at the boundary, reflection symmetry gives the leading correction
\[
 D=\lambda\left[\frac{c_s^2}{\Omega^2}\int f_x^2\,dx+\frac L2 f(-L/2)^2\right]+O(\lambda^2).
\]
The [review](binding_review.py) evaluates the periodic scalar response in Fourier space, independently of the nonlinear stationary solver. It samples isolated frozen profiles on the ring. It omits the exponentially small deformation of the matter tails required for exact finite-ring equilibrium. It tests the linear coefficient only.

If all sources have an identical shape times their rest energy, this first-order D is proportional to the square of the sum of those energies. Its charge derivatives divided by the respective clock frequencies coincide for shared clocks. The separate bodies still have different D/E. The explicit shape control at length 128 gives a shared clock coefficient below 10⁻¹³ in magnitude while its energy coefficient is −0.005676. This control is a diagnostic substitution, with the original shapes retained in the main calculation.

The actual profiles have different widths. Their first-order clock coefficient is +2.847 × 10⁻⁶ at length 128, −1.167 × 10⁻⁶ at 256 and −1.227 × 10⁻⁶ at 384. At the original load 0.5 the linear term at 128 predicts only +0.000001423 of the full +0.000093232 response. Higher orders dominate the residual there. The change of sign in the small-load approximation motivated a [separate check of the full equations](binding_limit.md).

## A clock response crosses zero on the two larger rings

The [first full-equation follow-up](binding_limit_results.json) used charge and background perturbations, two solver tolerances and the zero-load control. On length 384 the ratio slope was negative at load 0.002 and positive at 0.008. The sign at 0.004 remained unresolved. On length 256 the signs at 0.001, 0.002 and 0.004 were all unresolved. The coarse zero-load control had a spurious slope of \(2.60\times10^{-10}\).

The [additional refinement](binding_precision_results.json) repeats the three smallest loads and zero at all three lengths. It compares the original fine resolution with a new one at 192 samples per unit for field integrals, solver tolerance \(10^{-11}\) and initial derivative increment 0.001. The two finest zero-load controls have magnitudes below \(1.86\times10^{-13}\). Keep the original decisions alongside the new ones. The same fourfold sensitivity screen is applied to each consecutive pair of resolutions.

| Length | Load | Shared clock slope from b | From varying charges | Energy contrast, separate bodies |
|---:|---:|---:|---:|---:|
| 128 | 0.002 | +7.00 × 10⁻⁹ | +7.00 × 10⁻⁹ | −1.2783 × 10⁻⁵ |
| 128 | 0.004 | +1.66 × 10⁻⁸ | +1.66 × 10⁻⁸ | −2.5568 × 10⁻⁵ |
| 256 | 0.002 | −1.0234 × 10⁻⁹ | −1.0234 × 10⁻⁹ | −1.2415 × 10⁻⁵ |
| 256 | 0.004 | +5.7872 × 10⁻¹⁰ | +5.7854 × 10⁻¹⁰ | −2.4832 × 10⁻⁵ |
| 384 | 0.002 | −1.1435 × 10⁻⁹ | −1.1432 × 10⁻⁹ | −1.2410 × 10⁻⁵ |
| 384 | 0.004 | +3.3927 × 10⁻¹⁰ | +3.3908 × 10⁻¹⁰ | −2.4821 × 10⁻⁵ |

On each longer ring the sign bracket implies an intervening zero of the shared clock slope **if the same continuous stationary branch connects the endpoints**. This additional range was chosen after seeing the perturbation result. The separate energy contrast is negative at every sampled load. There is no bound excluding an interior zero of that contrast, and no dynamic release at the putative crossing. A vanishing first derivative for these two clocks at one background would be a local cancellation. Establishing universal clock behaviour would require additional charges, backgrounds and changes over time.

The early +0.10575% drift came from a time-dependent field, co-located waves prepared without their equilibrium self-field and a finite record of material cycles. A fractional change over a time interval and a slope per unit offset are different observables. Explaining that drift requires a dynamical calculation. This study provides no calibrated equivalence-principle measurement or prediction of cosmic expansion.
