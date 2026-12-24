# A pair of clocks can agree at one coupling and still respond differently in motion

24 December 2026 · [Frozen prediction](cancellation_forecast.json) · [Derivation](cancellation.md) · [Scheduled jobs and pinned revisions](runs.md#clock-cancellation-and-motion) · [Comparison data](cancellation_review_results.json)

**The author's forecast was accurate to about 0.05% for the original pair.** The cancellation concerns a derivative at a single background. Changing the charges, changing the ring or probing a time-dependent field breaks the agreement. At the inferred setting the ratio of passive scalar charge to measured inertia differs between the two bodies. The observed energy centroid has an additional response to the applied field.

## The prediction made before refinement

The inputs are \(Q_1/4=0.60\), \(Q_2/4=0.85\), length 384, \(g=c=1\), \(\lambda=\kappa/\Omega^2\). The clock contrast C is the derivative with respect to a uniform matter offset b of the log frequency ratio, second over first, for a co-located equilibrium. G is the difference of the log rest-energy derivatives, first minus second, for separate equilibria. All slopes are at b = 0. G is distinct from acceleration. No physical conversion of these dimensionless parameters has been assigned.

| Quantity | Frozen forecast from rounded data | New result |
|---|---:|---:|
| Positive cancellation load | 0.00374 | ≈ 0.0037418 |
| C evaluated at 0.00374 | 0 | −2.21 × 10⁻¹² |
| G evaluated at 0.00374 | −2.32 × 10⁻⁵ | −2.3207534 × 10⁻⁵ |
| Linear term of C | −1.228 × 10⁻⁶ | −1.22738357 × 10⁻⁶ |
| Quadratic term of C | +3.285 × 10⁻⁴ | +3.27743455 × 10⁻⁴ |

The [unaltered forecast](cancellation_forecast.json) was pinned in 2ecc55813841f77225de90ea3c94255c743d7920 before any of these simulations. It uses previous rounded readings, including the original bracket. The new load is 0.0481% above the forecast. The magnitude of G there at the **forecast input** differs from the forecast by 0.0325%. There were no forecast error bars. The finite negative C at that input is resolved.

The supplied polynomial itself has its positive zero at 0.003738204. Independently deriving the first two Taylor coefficients gives a quadratic zero at 0.003744952. The full nonlinear solve gives 0.0037417994 at order 208, with 0.0037417998 at order 160. We use 0.003741800 for subsequent comparisons. The [derivation](cancellation.md#analytic-expansion-without-fitting) differentiates the stationary integral equations successively in load and background, solving for all coefficients through \(\lambda^2 b\) with the same linearized operator. This gives an analytic recurrence with numerical quadrature. No polynomial was fitted to the new data.

An [independent boundary-value solver](composition_results.json) gives C of −2.244 × 10⁻¹² at the forecast input, −9.48 × 10⁻¹³ at 0.003741 and +1.39 × 10⁻¹² at 0.003743. Its charge-derivative calculation agrees on each sign. At 0.003741800 the background and charge estimates are +2.31 × 10⁻¹⁴ and −3.04 × 10⁻¹⁵, both smaller than the absolute zero-load residual of 1.85 × 10⁻¹³. This is a numerical cancellation within resolution. A zero between the two signed settings follows for a continuous branch.

## Ten clock types and 45 pair preparations

The table gives detected positive roots at length 384. Rows and columns label Q/4. The lower triangle repeats the same comparisons and is left blank. A dash means no sign change found at the sampled loads from 0.001 through 1. A tangent root or an unsampled pair of crossings remains possible.

| First / second | .45 | .50 | .55 | .60 | .65 | .70 | .75 | .80 | .85 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .40 | .51657 | .52358 | .51078 | .48149 | .43859 | .38435 | .32044 | .24798 | .16755 |
| .45 | | .58350 | .57975 | .55485 | .51144 | .45170 | .37727 | .28917 | .18780 |
| .50 | | | .61908 | .59804 | .55391 | .48847 | .40298 | .29802 | .17342 |
| .55 | | | | .60948 | .56294 | .49011 | .39155 | .26698 | .11511 |
| .60 | | | | | .53710 | .45374 | .33843 | .18950 | **.0037418** |
| .65 | | | | | | .37693 | .23922 | .05852 | — |
| .70 | | | | | | | .08834 | — | — |
| .75 | | | | | | | | — | — |
| .80 | | | | | | | | | — |

Each pair sources a different equilibrium. The comparisons share clock types. No claim of 45 statistically independent readings is intended. At the inferred load, the [additional direct evaluation](cancellation_review_results.json) resolves a nonzero C in 44 other pairs on length 384. The .40 and .70 pair gives −1.290 × 10⁻⁶. On length 512 even the original pair is slightly off its zero at that fixed input.

| Length | Pairs with detected root | Primary root | Largest root |
|---:|---:|---:|---:|
| 128 | 38 | — | 0.609625 |
| 256 | 39 | 0.00355941 | 0.618944 |
| 384 | 39 | 0.00374180 | 0.619082 |
| 512 | 39 | 0.00374457 | 0.619084 |

The [full matrix](cancellation_results.json) includes signs at the frozen input, all brackets and both quadrature orders. The spread persists as the ring grows. The forecast cancellation is specific to the tested composition and boundary conditions.

## The stronger fixed-energy test

At length 384 and the inferred load choose \(E=5.26288039491504\) from the primary pair. Vary the first charge, adjusting only the second to recover the same energy. Across sixteen compositions the maximum energy mismatch was \(7.11\times10^{-15}\). The original pair has \(D=0.0007754456090\). At \(Q_1/4=0.40,\ Q_2/4=1.1850148170\) the change in D is \(+1.0893973\times10^{-6}\). The exchanged pair reproduces the original value. All fourteen nontrivial changes exceed the numerical screen. At length 512 the corresponding largest change is \(+1.0893920\times10^{-6}\).

This directly excludes a single \(D=f(E)\) on the sampled family. It also clarifies the [local argument](composition.md). At fixed energy,
\[
  \frac{dD}{dQ_1}=-\omega_1 C .
\]
For the primary pair this tangent is numerically zero. Changing \(Q_1/4\) by −0.001 or +0.001 increases D by \(4.75\times10^{-12}\) and \(4.66\times10^{-12}\) respectively. The data are consistent with a local minimum along this energy contour. Equality throughout an open regular family would require the tangent to vanish throughout that family. A single stationary point does much less.

## What is actually moving?

The [travelling solutions](scalar_inertia.md) include the comoving self-field. Each signed speed changes the scalar profile because the scalar travels at half the matter channel speed. Use the complete momentum at velocities ±0.02, ±0.01 and ±0.005. The primary rest energies, slope of total momentum and direct scalar charges on the finest grid are

| Q/4 | E | \(M_I=dP/dV\) | \(Q_s\) | \(Q_s/M_I\) |
|---:|---:|---:|---:|---:|
| 0.60 | 2.25842186 | 2.25884259 | 2.25856212 | 0.9998758354 |
| 0.85 | 3.00485536 | 3.00562443 | 3.00511175 | 0.9998294265 |

The change between the two extrapolations of the inertial masses is at most \(4.31\times10^{-8}\) for these bodies. The two measured masses agree with the static stress calculation within \(2.9\times10^{-9}\). The travelling carrier can have a phase twist at the periodic seam. Its envelope is negligible there. This is a localized momentum test.

With \(R=\int h_x^2/\kappa\,dx\), the travelling-wave calculation gives \(M_I=E+LP_0+(1-s^2)R\), while \(Q_s=E-LP_0+s^2R\). Here \(s=1/2\). Replacing rest energy by measured inertia **reverses the contrast** from −2.32187 × 10⁻⁵ to +4.64089 × 10⁻⁵. At the forecast input the corresponding numbers are −2.32075 × 10⁻⁵ and +4.63866 × 10⁻⁵.

### Does the centroid follow that impulse?

The [motion experiment](inertia_results.json) applies opposite incident slopes to each object. At time 24 with slope magnitude 0.000075, take the negative odd part divided by the integrated incident gradient and measured inertia. For acceleration use the second difference at half-window 4, normalized to the corresponding incident gradient history. Positive contrast means a stronger response for the first body in this convention.

| Contrast | Reciprocal field | Same incident wave, feedback disabled | Difference |
|---|---:|---:|---:|
| Normalized impulse | +4.67772 × 10⁻⁵ | +3.68679 × 10⁻⁷ | +4.64085 × 10⁻⁵ |
| Full energy-centre acceleration | +3.34504 × 10⁻⁴ | +3.09802 × 10⁻⁴ | +2.47015 × 10⁻⁵ |
| Energy-centre acceleration excluding incident interaction energy | +2.33213 × 10⁻⁵ | −1.34776 × 10⁻⁶ | +2.46691 × 10⁻⁵ |

The passive readings are controls with their own physics. The subtraction is a diagnostic of feedback. The original signed results remain in the comparison. The raw impulse changes from +4.78547 × 10⁻⁵ to +4.67772 × 10⁻⁵ in the last spatial refinement. The full acceleration contrast changes from +3.31998 × 10⁻⁴ to +3.34504 × 10⁻⁴. At t = 24, the acceleration contribution after subtraction is +2.47082, +2.47015 and +2.46990 in units of 10⁻⁵ for slope magnitudes 0.0003, 0.000075 and 0.00001875 on their finest available matched grids. Changing the half-window to 8 at 0.000075 gives +2.44882 × 10⁻⁵.

The feedback contribution changes sign between times 8 and 16 and reaches +5.17743 × 10⁻⁵ at time 40. The impulse contrast remains close to the inertial prediction. Energy exchanged with the external field and motion of the extended field both affect a measured centre. There is a resolved difference in this finite protocol. It does not establish a time-independent point-body acceleration, a universal impossibility result or an empirical equivalence-principle violation.

## Frequency separates a common response from a persistent equality

The [harmonic experiment](frequency.md) imposes a small uniform offset in the matter Hamiltonian. For the closed ring the following are signed log-frequency contrasts per unit drive at the inferred setting.

| Angular frequency | Contrast |
|---:|---:|
| 0 | −1.91 × 10⁻¹⁴, unresolved |
| 0.00001 | +4.73 × 10⁻¹¹ |
| 0.0001 | +4.73 × 10⁻⁹ |
| 0.001 | +4.73 × 10⁻⁷ |
| 0.01 | +4.76 × 10⁻⁵ |
| 0.04 | +8.48 × 10⁻⁴ |
| 0.12 | +1.98 × 10⁻² |

At low frequency the change is approximately \(0.473\,\nu^2\) in these units. Feedback disabled gives \(4.735\times10^{-7}\) at 0.001 against \(4.729\times10^{-7}\) with feedback. Material response alone already gives most of this effect. Increasing only the first or the second coupling by 1% gives static contrasts of −0.01000639 or +0.01000640. Independent phase symmetries remain. No phase locking was imposed.

The closed conservative solution away from singular frequencies has real response. Allowing an outgoing scalar perturbation instead gives at 0.04 a relative phase of \(2.58\times10^{-7}\) radians and emitted mean scalar power \(2.38\times10^{-9}\) per squared drive amplitude. Changing the perturbation boundary also changes the static derivative. The open control keeps the original equilibrium. These [response data](frequency_results.json) exclude static clock equality as a sufficient condition for dynamic equality. They do not predict the earlier 0.10575% finite drift in a different preparation.

The [first frequency reduction](frequency_first.json) failed an endpoint check even though the centre looked correct. The far phase variable was 133.65 in the primary static calculation. With the endpoint explicitly imposed and charge fixed, the whole static phase profile agrees within \(4.74\times10^{-14}\), and the auxiliary multiplier is \(1.18\times10^{-14}\) or smaller there. The corrected sweep passed all four tests. The [reunion and switch-off study](clock_paths.md) tests finite histories separately.
