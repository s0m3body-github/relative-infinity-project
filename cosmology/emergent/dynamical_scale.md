# Can a field couple to the binding energy of a clock?

Supplement to [Reciprocal Matter and Emergent Geometry](reciprocal_geometry.md) · [Frozen predictions](collective_forecast.md) · [Screening derivation and separation](collective_law.md) · [Runs and recovery](runs.md#collective-screening-and-dynamical-scale)

**The second scalar can sense the binding energy of the first. Its own potential energy is still missing from its source.** Weakening that second load and increasing the range reduces the mechanical difference. A clock timing a reflected signal can give a different answer even in that regime. The final experiment compares two signal paths with the *same* moving material clock.

## 1. What the common metric supplies

Use the classical matter equations of [Paper II](reciprocal_geometry.md#1-two-fields-with-different-roles), signature \((+,-)\), and unit characteristic speeds. In the matter and h sectors introduce \(g_{\mu\nu}=e^{2b}\eta_{\mu\nu}\). Then \(\sqrt{-g}=e^{2b}\) and \(\sqrt{-g}g^{\mu\nu}=\eta^{\mu\nu}\). The scalar kinetic term is unchanged. The potential term acquires the weight \(e^{2b}\).

For the spinor write \(\Psi=e^{-b/2}\psi\) in the conformal frame. The first-order symmetrized kinetic density has factors \(e^{2b},e^{-b},e^{-b}\) from the volume, inverse frame and spinors. Derivatives of the common real prefactor cancel in the antisymmetric derivative. The spin connection contributes an anticommutator of a gamma matrix with an antisymmetrized pair, zero in two dimensions. The current-current interaction has two frame currents of weight −1 each, cancelling the volume weight. The mass bilinear has one such weight, leaving \(e^b\) multiplying the internal mass \(e^h\). This explains the two exponents and the reciprocal null-coordinate map for a prescribed flat conformal background.

Now keep the reference coordinates and **postulate** a separate kinetic and potential density for b. With \(\rho=\sum_i 2\mathrm{Re}(u_i^*v_i)\), \(m=e^{b+h}\) and \(\Box=\partial_t^2-\partial_x^2\), the added terms and equations are
\[
 {\cal L}_{h,b}=\frac{(\partial h)^2-2 e^{2b}V(h)}{2\alpha}
             +\frac{(\partial b)^2-2 U(b)}{2\kappa},\qquad
 {\cal L}_{\rm mass}=-m\rho ,
\]
\[
 \Box h+e^{2b}V'(h)=-\alpha m\rho,\qquad
 \Box b+U'(b)=-\kappa\, j_b,\qquad
 j_b=m\rho+2e^{2b}V(h)/\alpha .
\]
The shared geometry specifies the coupling of matter and h. It leaves the b dynamics an independent choice. In the omission control the h potential loses its b dependence everywhere, including the h equation.

### Where the second coupling stops

On an isolated stationary branch with fixed charges and zero vacuum energy scale the matter ports as \(d^{1/2}\psi(dx)\), and the two scalar profiles as \(h(dx), b(dx)\). The spatial kinetic, quartic and gradient energies together have weight +1, the mass term weight zero, and both potential energies weight −1. Stationarity in d gives equality of the first and last groups. Define \(P_h=\int e^{2b}V(h)/\alpha\,dx,\ P_b=\int U(b)/\kappa\,dx\). Consequently
\[
 E=\int m\rho\,dx+2P_h+2P_b,\qquad
 \boxed{\int j_b\,dx=E-2P_b.}
\]
Here \(M=E\) requires a regular translating branch with common speed and vanishing boundary stress. For a finite-range quadratic field \(U=\nu^2 b^2/2\), an even incoming unit drive measures \(A=\int\cosh(\nu x)j_b(x)\,dx\), by variation including the external source work. The weighted charge can differ from the unweighted one. Boundary stress, finite-size sampling and the energy of b are distinct corrections.

## 2. Screening returns at fixed load

The [stationary experiment](second_scale.md) fixes \(\mu_h=1/4,\ \alpha=0.15\mu_h\), uses \(V=\mu_h^2 h^2/2\), and varies the b range \(L=1/\nu\) at \(\kappa=\tau\nu\). X and Y have angles 0.40 and 1.29877495384. Let \(E_*\) be the isolated energy of the dressed matter and h at b zero. A nearly constant b across that object scales its energy to \(e^b E_*\). With a localized initial branch and smooth response the [narrow-source argument](collective_law.md) now gives
\[
 w=W(\tau E_*/2),\qquad R=A/M\longrightarrow(1+w/2)^{-1},
 \qquad C\longrightarrow(1+w)^{-1}.
\]
Thus a fixed positive load permits a finite discrepancy even as the range grows. The two small quantities required here are the ratio of dressed size to range and the load of the new field.

[Recomputed profiles](collective_checks_results.json) give the following stationary contrasts \(2(R_X-R_Y)/(R_X+R_Y)\).

| Range | Full, \(\tau=0.001\) | Full, \(\tau=0.0001\) | Omission, \(\tau=0.001\) |
|---:|---:|---:|---:|
| 16 | 0.006061 | 0.005621 | 0.068535 |
| 32 | 0.001886 | 0.001443 | 0.063622 |
| 64 | 0.00084020 | 0.00039784 | 0.062395 |
| 128 | 0.00057870 | 0.00013643 | 0.062089 |
| 256 | 0.00051331 | 0.00007107 | 0.062012 |

At \(\tau=0.05,L=256\) the full contrast is still 0.021375. X and Y give \(R=0.982200,0.961428\) against limiting 0.982168 and 0.961422. This rules out simply increasing the range to obtain universality at these loads.

The [original reduction](second_scale_results.json) had 14 heavy-source tail failures and a failed independent test. A [finer exterior grid](collective_checks.md) repeats all 240 inputs with spacing at most 1/80 of a b range. The independent source comparison previously missed its \(3\times10^{-7}\) tolerance at \(9.67\times10^{-7}\). The revised maximum mismatch was \(2.18\times10^{-9}\) or less. The largest changes in R and C were \(2.62\times10^{-11}\) and \(1.77\times10^{-6}\) or less. All nine checks passed. The dynamic releases retain their original initial data and independent mesh checks.

## 3. Direct acceleration against the same source

In [matched releases](field_fall.md) a source of three independent 0.85 waves attracts either X or Y. Reuse its isolated preparation within each theory. Allow both probe and source to move. The periodic length is \(4d\), where \(d=6L\) in the main comparison and \(L=64\). Fit on \([L,3L]\) in the initial rest coordinates. Write \(\eta=2(a_X-a_Y)/(a_X+a_Y)\). The first two accelerations divide the change in total momentum or the incoming stress by the independently prepared inertia. The next two fit motion of the matter. The last times a reflected ray at a supported station.

| [Signed contrast](field_fall_results.json) | One scalar, load 0.15 | Two scalars, \(\tau=0.001\) |
|---|---:|---:|
| Momentum slope | +0.05814997 | +0.00084018 |
| Stress at both cuts | +0.05811730 | +0.00084009 |
| Charge centre | +0.07083221 | +0.00094573 |
| Central reflector | +0.07092038 | +0.00100648 |
| Station radar | +0.06485878 | −0.02968514 |

The old +0.05745 prediction captures the sign and scale of the impulse. Its difference from the computed value exceeds the mesh change. The old late-window momentum and charge readings are +0.05884 and +0.06209. The first release is a superposition of stationary profiles, allowing field relaxation. A motion-independent single value for every detector and window would misdescribe these data.

For the full model the two momentum accelerations are about \(1.44554\times10^{-7}\) and \(1.44432\times10^{-7}\). The relative energy drift on the finest grid stays below \(8\times10^{-9}\). For each acceleration let \(g_i\) be the absolute change between successive second-order extrapolations on 8, 16 and 32 cells per unit. The contrast sensitivity \(2(g_X+g_Y)/|a_X+a_Y|\) is \(3.50\times10^{-7}\) for momentum, \(1.00\times10^{-5}\) for the charge centre and 0.00101 for radar. These are numerical sensitivities, with no statistical interpretation.

In the [reversed-source comparisons](station_clock_results.json) at tenfold lower load, momentum gives +0.000397834 and the charge centre +0.000394930. Both momentum contrasts agree closely with their independent stationary predictions. For a separate, closer release at \(d=4L\), the omission gives +0.06238 and the full model +0.00085 with mesh sensitivities 0.00120 and 0.00090. The latter comparison resolves the improvement but cannot resolve a small nonzero full contrast on its own.

### Why the radar contrast reverses

The supported station's rate is \(e^{h+b}\) divided by its launch value. The probe brings its scalar field with it. For an isolated log profile \(\phi\) and a measured charge displacement X, a rigid translation predicts the rate factor
\[
 \exp[\phi(x_s-X(t))-\phi(x_s)].
\]
At small acceleration the radar gain is approximately \(1+r\phi'(r)\) at distance r. The [station experiment](station_clock.md) uses the complete rate prediction, reflected events common to all stations and opposite source directions. Its reduction differs from the one-direction fit above.

![Station distance and the radar contrast with and without the translated field](station_effect.svg)

At station −8 the observed contrast is −0.02937503 and the translation prediction is −0.02938117. Dividing the rate by that factor gives +0.00101776 against +0.00101096 with a coordinate standard. Across both sides and five distances the [maximum absolute difference](collective_audit_results.json) between raw and predicted contrasts is 0.00003069, below the mesh sensitivity at −8 of 0.00106. The plotted bars measure the change of extrapolation. This explanation needs the independently measured charge trajectory and the isolated profile. A single supported receiver cannot infer that correction from its radar times alone.

## 4. Can the short echo shrink while the long echo grows?

Use the [autonomous release protocol](scale_release.md). A decreasing potential \(U=e^{-2b}/(2\cdot384^2)\) supplies positive acceleration from rest at \(b=0\). Without feedback the homogeneous solution is \(b=\log\cosh(t/384)\). This potential is a hypothesis. The other controls use equal initial energy in free motion, a quadratic potential with and without displacement, and joint equilibrium. Turning off b feedback keeps the internal h interaction.

In the older [one-field control](zero_echo_results.json), [recombining the four preparations](collective_audit_results.json) gives −0.203809 percentage points for matter in the displaced case, of which −0.024483 is the interaction. The magnitude increases by 13.653% relative to the zero-displacement response. In the new [co-centred AB runs](scale_release_results.json) on the 48-unit ring, the rolling potential gives +108.764%, +45.036% and −19.598% growth at loads \(\kappa=0,3\times10^{-5},10^{-4}\), comparing emissions 0 and 480. The two joint equilibria under the quadratic potential are consistent with zero growth.

In a [separate preparation](background_binding.md) place A and B at initial gap 36 on the 96-unit ring. A has angle 0.60 and B 0.85. Read one material phase at the first moving reflector. Time a direct signal reflected by its partner and a second signal travelling once around the ring in each direction, reflected at the moving emitter after the outward lap. Both signals are transparent and travel at unit coordinate speed. Use the same initial direction and emission times 0 through 352 in steps of 16. The round trips have different lengths and sample different epochs. The separation column gives the coordinate gap of the marks at the last send.

| [Paired echoes](local_echo_results.json) | Final separation | Direct radar growth | Long radar growth |
|---|---:|---:|---:|
| AB, feedback off | 35.60008 | +52.851% | +70.824% |
| AB, \(\kappa=0.00003\) | 34.42947 | +31.382% | +48.185% |
| AB, \(\kappa=0.0001\) | 31.35814 | **−7.018%** | **+11.508%** |
| XY, \(\kappa=0.0001\) | 31.26861 | **−7.673%** | **+11.004%** |
| AB, opposite sites initially 48, \(\kappa=0.0001\) | 48.00000 | +10.578% | +11.737% |

The direct AB distance at the higher load goes from 4.18700 to 3.89314 in half round-trip cycles, the long one from 11.25297 to 12.54800. Maximum differences between the two grid extrapolations are 0.00000851 and 0.00000962 cycles or less. Both mirrored pairs reproduce their respective signs and magnitudes. At the lower load the marks approach while **both** radar distances grow. At the higher load the short path actually shrinks over the observation interval. The antipodal control keeps the gap fixed. This is a finite comparison in one periodic system. It establishes neither an orbit nor a permanently bound subsystem.

### Longer histories and failed clocks

In the [longer co-centred experiments](background_binding_results.json) at the lower load the 96-unit AB radar growth peaks at +195.70% at send 1040 and reaches −1.595% relative to launch by send 2112. The 48-unit AB case peaks at +78.98% at 864 and ends at +31.03%. Both reverse. These longer histories concern the co-centred preparations only.

Six initially coasting preparations lost a monotone clock on all three grids. The [recovery](local_echo.md) reproduces all 18 failures and keeps only round trips completed on the common valid prefix. The final usable sends for AB at 48 light, 48 dense and 96 dense are 1824, 992 and 1488. For XY they are 1888, 1008 and 1456. The radar maxima occur before these limits. No late distance was assigned through a failed phase record.

The model can produce a temporary increasing long echo alongside a decreasing local echo. Whether a longer-lived state can preserve a working clock, a bound pair and continuing expansion at fixed couplings remains open. The key outstanding mechanical test is a comparison with an independently realized moving material receiver, retaining the raw station record and an independent stress measurement. These mathematical experiments carry no new credit in the [measurement register](../../synthesis/relativity/individual/README.md).
