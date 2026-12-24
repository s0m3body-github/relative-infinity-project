# Can one scalar coupling give equal clocks and equal fall?

24 December 2026 · [Autonomous law](protocol.md) · [Study register](runs.md) · [Joint comparison](joint_results.json)

**The same condition selects both frozen limits. The evolving profiles fail both exact equalities.** The residual in matter momentum is particularly informative. Almost all of it has the opposite sign in the momentum of the sourced scalar. A smaller, resolved charge dependence remains even after including that field. Material clocks still drift. These findings are for a one-dimensional model with no atomic, gravitational or cosmological fit.

## What the factorization predicts

Let \(m=1+\phi,\ g=1+\eta\phi,\ c=1\). These are hypotheses. At fixed conserved charge \(Q\), put \(\alpha=Qg/(4c)\). The rest family has \(M=4cm\sin\alpha/g\) and \(\omega=m\cos\alpha\). For any differentiable scalar dependence within that family,

\[
 d\ln M=d\ln m+(\alpha\cot\alpha-1)d\ln(g/c),\qquad
 d\ln\omega=d\ln m-\alpha\tan\alpha\,d\ln(g/c).
\]

On \(0<\alpha<\pi/2\), the derivative of \(\alpha\cot\alpha\) has numerator \(\sin\alpha\cos\alpha-\alpha<0\), while \(\alpha\tan\alpha\) increases. For two distinct positive charges either equality of fractional responses forces \(d\ln(g/c)=0\), and this condition suffices for both. The localization and positive clock branch matter. In these runs only \(g\) varies relative to constant \(c\). No experiment varied two nonconstant rates in proportion.

The [force test](universal.md) also uses an exact field-level relation. With \(B=2\operatorname{Re}(u^*v),\ R=|u|^2,\ L=|v|^2\), the explicit position dependence of the matter Hamiltonian gives \(\dot P_m=-\int (B-\eta RL)\phi_x\,dx\). At launch on the frozen branch with a slowly varying gradient this recovers the mass derivative. The time-evolved density is free to depart from that shape.

## Same charges, two different experiments

Keep \(Q/4=0.60,0.85\). The clock column is the signed extremum of the second clock over the first relative to the first complete cycle, in the original early interval. The frozen estimate uses the actual scalar history and conserved charges at that same comparison. The gradient experiment substitutes each body separately at the same site, reverses a weak slope of magnitude 0.0003 and integrates for 24 time units. The reported impulse is the first body's response minus the second's. Each response is the negative odd part of the momentum change divided by initial matter energy and integrated incident slope. The reciprocal column includes only matter momentum. All rows use the finest mesh. The normalization, signs and [complete response records](force_results.json) allow comparison without an adjustable conversion to experimental units.

| η | Frozen clock change | Observed change | Launch impulse prediction | Fixed gradient | Reciprocal | Early radar growth |
|---:|---:|---:|---:|---:|---:|---:|
| −1 | +4.6747% | +4.7065% | −0.130311 | −0.130301 | −0.113506 | +2.5174% |
| 0 | 0 | +0.10575% | 0 | +0.00000157 | +0.00495154 | +2.11969% |
| 0.25 | −1.2467% | −1.2525% | +0.032578 | +0.032577 | +0.035332 | +1.9902% |
| 0.5 | −2.6108% | −2.5900% | +0.065156 | +0.065154 | +0.066005 | +1.8517% |
| 1 | −5.4033% | −5.3823% | +0.130311 | +0.130306 | +0.128204 | +1.5544% |

Of the five prescribed choices, η = 0 gives the smallest absolute contrast for both instruments while early growth persists. The input coefficient predicts the sign and approximate size of both larger departures in their respective sign conventions. Neither the finite-time reciprocal impulse nor the clock drift can be inferred exactly from the other. The extrema occur at different cycles. This is a grid of hypotheses, with no inference of an optimal fitted coupling.

### What changes when the source responds

At η = 0, the fixed and passive contrasts of +1.57 and +1.58 in units of \(10^{-6}\) are smaller than the respective last mesh changes 4.26 and 4.32. At full reciprocal response the matter contrast is +0.00495154 with mesh change 0.00000347. The normalized energy and amount centroid displacement contrasts are +0.00212501 and +0.00055646. Even a small momentum difference cannot by itself establish universal trajectories. The centroid of the energy also responds to the location of work done within the body.

Write \(\phi=f+h\), where \(f\) evolves passively from identical data and \(h\) starts from zero. The [momentum balance](exchange.md) fixes the sign independently of the computed contrast,

\[
 P_h=-\int h_t h_x\,dx/\kappa,\qquad
 \Delta(P_m+P_h)=-\iint(B-\eta RL)f_x\,dx\,dt .
\]

| η = 0, susceptibility 0.5 | Finest contrast | Absolute change from preceding mesh |
|---|---:|---:|
| Matter | +0.0049515360 | 0.0000034654 |
| Sourced scalar | −0.0050038099 | 0.0000007489 |
| Sum | −0.0000522739 | 0.0000042142 |
| Incident force integral | −0.0000522741 | 0.0000042137 |

[Independent replay and work records](exchange_results.json) give a signed closure error of \(1.81\times10^{-10}\). The remaining difference exceeds the specified fourfold mesh-change screen. At susceptibility 0.05 the matter contrast falls to +0.00050247 and the sum to −0.00000391. At η = 1 and susceptibility 0.5 the sum remains +0.12880525. This cancellation is specific to the response being tested. The sum includes all emitted radiation, even after it has left the body. It is an accounting identity for distributed momentum. A local detector follows a particular material feature. A self-consistent field initially bound to the object could also give a different result from this initially undressed release. Mesh changes are sensitivities without a rigorous truncation bound.

### Why there is still clock drift

For the local counter \(S=u+v\), the instantaneous angular frequency is

\[
 -\operatorname{Im}(\dot S/S)=
 m+\operatorname{Im}[(u_x-v_x)/S]
 -g\operatorname{Re}[(Lu+Rv)/S].
\]

In the [spatial reconstruction](reconstruct.md) these terms are obtained independently of the time differences used by the original phase counter. At η = 0 the frozen model gives zero drift. Replacing total charges by the charges inside \(|x|\le16\) predicts −0.00000565 at cycle 14. The observed drift is +0.00105754. Integrating the complete spatial expression gives +0.00106253. At time 120.625 the spatial term exceeds its frozen value by 0.0042400 and 0.0009005 for the two clocks. The nonlinear corrections of −0.0050956 and −0.0010091 cancel these changes unequally. At η = 1 the spatial reconstruction gives −0.05381894 against −0.05382343 at cycle 24. This locates the discrepancy in the evolving profiles. The relative roles of finite response time, emitted waves and distortion by the local scalar remain open.

## Why the width and radar percentages differed

The original width was \(W=Q/\rho(0)\). The transmitter and ideal reflector stay fixed and the propagation speed is one. The centre excursion diagnostic stays below \(4.48\times10^{-9}\) in the primary record. No motion or propagation parameter was fitted.

| Comparison using the primary record | Apparent growth |
|---|---:|
| Inverse width at time 96 compared with 0 | +5.76033% |
| Inverse width at the two launches, times 0 and 34.05896 | +0.13306% |
| Integral of inverse width over [34.05896, 130.05896] versus [0, 96] | +2.08057% |
| Same paths using the complete local phase equation | +2.11974% |
| Recorded change in echo distance | +2.11969% |

Most of the discrepancy comes from comparing different intervals. A changing profile supplies the remaining correction. Solving for the launches again using the integrated field equation reproduces the three echo readings within \(4.83\times10^{-5}\) cycles. The [original reduction](ruler_results.json) retains its failed calibration check. The infinite-line identity used the charge truncated by a 48-unit box. On the fine mesh the first missing tail of \(1.033\times10^{-9}\) predicts the observed \(6.481\times10^{-10}\) mismatch. The [audit](joint_results.json) doubles the domain and separately uses exact infinite-profile charge in that identity. Both remove the mismatch at the original tolerance. The trajectories, sampled charges and radar results are unchanged.

### How many independent expansion predictions?

Let \(C(t)\) be the accumulated material cycles, \(s=C^{-1}(N)\), and \(A_d(N)=C(s+d)\). For fixed identical stations and phase-preserving transport,

* \(1+z=A'_{48}(N)\) in the limit of a short wave train. The finite packet interval is \(\int_N^{N+1} A'_{48}(x)\,dx\).
* \(A_{96}=A_{48}\circ A_{48}\) and \(D(N)=[A_{96}(N)-N]/2\). The reported growth and curvature are finite differences of this last function.

Thus **one transfer function** generates all four signatures once the timing convention and identical legs are stipulated. One scalar redshift sample does not determine the four readings. Their separate signs still test distinct features of the history. The extra clock ratio, matter widths and release trajectories give new constraints. Changing the endpoint clocks, the path or the reflector would require revisiting this count.

## Is attraction an interference effect?

The [long exposure](history_results.json) confirms a later radar decline on all grids for 13 of the 14 early cases. The last, a weak broad gradient, loses its clock on all grids. The primary first decline is cycle 17. The original short-ring release at 12 units gives convergence order 2.00032 from unrounded results and conditional extrapolation 3.14187292 at time 96. This number has no established connection to π. The original crossing at time 176 precludes interpreting that release as a stable orbit.

The [larger-ring study](mediation.md) separates profiles by 12, 24 and 48 on length 192. Two independent sectors have exact independent phase symmetry and no direct coupling in the absence of the scalar. Coherent profiles in the same sector provide a stricter control. Compare the signed separation change 36 units after the nominal scalar travel time \(2d\), at the same phase with active and frozen field. These comparisons use unequal charges and η = 0.

| Initial distance | Independent sectors with response | Shared sector, frozen scalar | Shared sector, response minus frozen |
|---:|---:|---:|---:|
| 12 | −0.895239 | −0.482741 to +0.465857 | −0.941920 to −0.852848 |
| 24 | −0.864730 | −0.000595 to +0.000596 | −0.864904 to −0.864559 |
| 48 | −0.803542 | −0.00000213 to +0.00000213 | −0.804091 to −0.802996 |

At 48 the normalized initial tail contact is \(1.13\times10^{-11}\). The independent-sector result changes from −0.803472 to −0.803542 on the last refinement. A common inward component survives in every sampled coherent phase, with some residual phase dependence. Nine [individual records](mediation_results.json) for the in-phase equal-charge pair at 12 lose separate peak identification and remain marked. The delay-matched times differ, so these changes do not define a force law in distance. They include possible deformations of density peaks.

Injecting a compact new source at time 12 produces no detected change before the strict nearest-neighbour bound in any delayed trial. At distance 48 the earliest allowed time is 56. On the fine mesh at η = 0 the matter and scalar injections cross \(10^{-10}\) at 60.75 and 71.25, and \(10^{-7}\) at 67.25 and 83.25. These are threshold crossings of a coupled system with one-speed matter and half-speed scalar. They cannot by themselves identify a scalar wavefront.

The [reversal study](turn.md) keeps the return path fixed as density, domain and potential curvature change. For free fall the next discriminating comparison would prepare a stationary self-field before applying the same incident gradient, measure a finite comoving region and account separately for outgoing momentum flux. No result here establishes GR/SR parity, a universal acceleration law or a cosmological expansion history.
