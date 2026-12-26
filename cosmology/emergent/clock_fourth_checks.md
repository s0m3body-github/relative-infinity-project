# What the fourth-order calculation predicts

[Proof](clock_fourth.md) · [First protocol](clock_fourth_protocol.md) · [Rational and physical controls](clock_bounds_protocol.md) · [First reduction](clock_fourth_results.json) · [Second reduction](clock_bounds_results.json) · [Reproduction](runs.md#fourth-order-clock-response)

**The leading common rate follows from [classical conformal covariance](extended_clocks.md#1-which-time-does-the-instrument-measure).** The additional prediction concerns finite size. Each member of this family of extended clocks has a tidal rate coefficient $K$ and a mechanical size coefficient $B$. Matching $K$ leaves the mechanics distinct. It also guarantees a second direction of cancellation in the local forced linear problem.

## Check the proof and both numerical certificates

The [projection and real integral](clock_fourth.md) determine $T$. The [elementary sign proof](clock_signs.md) then uses only bounds on $g''$, the sign of the kernel derivative and elementary inequalities in the angle. A reader can check the universal statement without installing Arb. The interval calculations give additional quantitative margins.

From the repository root, the first command below needs only Python 3.10 or later. It reconstructs all 128 integer lower bounds, checks each against its own cell, repeats a deliberately inconclusive case and reconstructs the tone data from the signed inputs. The second includes both Arb checks with python-flint 0.9.0.

~~~sh
python3 -S -m cosmology.emergent.clock_sign_audit
python3 -m cosmology.emergent.clock_sign_audit --arb
~~~

The [audit record](clock_sign_results.json) retains all 64 pairs of new Arb lower endpoints. The earlier adaptive 88-bit calculation reproduced all 20 accepted intervals, including the four splits. The new 160-bit run used 64 equal cells, without adaptive splitting. The [rational calculation](clock_bounds_results.json) independently recovered $D_2\ge1.652$ and $D_4\ge49.393$. These are downward-rounded lower bounds for the regular derivative numerators. The point checks of the elementary identities at 151 endpoints and interior points are regression tests. The proof covers angles between them.

### Reported sideband extrapolations

The follow-up supplied six individual angle values and a separate quadrature of the difference. Their underlying solver and grids were unavailable for replay. Differences below use project minus supplied, with the supplied values at their reported precision.

| Angle | Project $T$ | Reported $T$ | Difference |
|---|---:|---:|---:|
| 0.4 | −398.045567298 | −398.0441 | −0.00146730 |
| 0.6 | −40.805169780 | −40.8050 | −0.00016978 |
| 0.85 | −6.863955940 | −6.8639 | −0.00005594 |
| 1.0 | −3.387405352 | −3.3874 | −0.00000535 |
| Matched to 0.6 | −1.780150737 | −1.78015 | −0.00000074 |
| 1.5 | −3.963628741 | −3.9636 | −0.00002874 |

The reported quadrature gave $A=39.02501904$, consistent with $39.025019043355799$. The reported 75 matched pairs had ratios from about 0.0009 to 0.112. Those extrema describe the supplied sample only. The reported monotonicity on 150 points and these extrapolations add numerical checks of different parts of the calculation.

At slope $r=0.24$ the exact-match quartic coefficient $(r^2-1)(Ar^2-\Delta J)$ is **+0.4830532091**. With the second tone at 1% amplitude, its magnitude first exceeds the printed tangent signal at $k=0.04$ on the tested halving grid. The mixed RMS ratio from 0.02 to 0.01 is 16.33920854. Neither 0.005 nor 0.0025 resolves the tangent contribution, so neither supplies a further measured ratio. This crossover depends on the specified contamination, slope and preparation.

## The exact pair and the supplied checks

Set the first angle to $0.60$ radians. Use second minus first for susceptibilities and signed force gaps. The supplied independent calculation used complex sidebands and centre shooting. Its values motivated these retrospective tests. Its code, cutoffs and four diagonal sample points were unavailable. The [sideband calculation here](clock_sidebands.py) was written from the field equations. The two calculations share the model and centre reading.

| Quantity | Supplied check | Project result and method |
|---|---:|---|
| Source transform | 18 digits | Absolute error less than $1.4\times10^{-36}$ at 12 profile and wavenumber combinations |
| $\Delta K$ for 0.85 | +0.473431049381689 | +0.4734310493816886 by direct formula |
| Static crossing wavenumber | 0.570295894583584 | 0.5702958945835839 by bracketing |
| Common static response | 1.232110536964 | 1.232110536963757 |
| Exact partner, rounded for display | 1.2987749538375276822 | 1.29877495383752768219969121 |
| Matched $\Delta J$ | +2.760418780544 | +2.7604187805439144 |
| Unit response at $\nu=k$ | Within $3\times10^{-12}$ at four points | Largest real error $5.44\times10^{-12}$ or less on a different 16-point set |
| $A$, extrapolation from 0.02–0.06 | +39.025 | +39.02500793 from complex sidebands |
| Tangent, $k=0.16$ | $-4.631052\times10^{-5}$ | $-4.63105251\times10^{-5}$ from complex sidebands |
| Tangent, $k=0.08$ | $-7.0356\times10^{-7}$ | $-7.03571783\times10^{-7}$ from complex sidebands |
| Increase in absolute force gap after swapping partners | 60.8% | 60.77197% at range 64 |

For the static comparison the direct profile integral uses the two analytic continuations $U,V$ below. On the real line $j=U^2+V^2$. The integration is over $0\le x\le100$, doubled. Beyond the cut, $|\cosh(sx\pm ia/2)|\ge e^{sx}/4$ gives the absolute tail $32s e^{-200s}$. The [enclosures](clock_fourth_results.json) cover angles 0.60, 0.85, 1.29877495384 and 1.30 at $k=0.10,0.570295894584,2$. The crossing is a separate floating-point root of the difference of the two static derivatives.

The [calculation](clock_fourth.py) at 128 and 224 bits brackets the exact second angle by strict signs of $K(a)-K(0.60)$ starting at $5/4,11/8$. The other root is unique by concavity. Both calculations enclose the following values to within one unit of the last digit shown.
$$
 T_1=-40.80516978000161826,\quad T_2=-1.78015073664581934,\quad
 A=39.02501904335579892,\quad
 r_0=\sqrt{\Delta J/A}=0.26595975542543217030 .
$$
This determines the tangent without a fit to observed zeros. The [rational certificate](clock_bounds.py) independently verifies the signs for every matched pair. Its two derivative bounds depend on the real integral in the proof. Neither method certifies a numerical radius for the local branch.

## How the dynamic cross-check works

For a uniform or cosine drive, remove the carrier $e^{-iwt}$, set $s=\sin a,\ w=\cos a$, and use
$$
 U=s/\cosh(sx-ia/2),\quad V=s/\cosh(sx+ia/2),\qquad
 \delta u=(a_+e^{-i\nu t}+\overline{a_-}e^{i\nu t})/2
$$
with $b_\pm$ for $\delta v$. The symbols $a_\pm$ are perturbation amplitudes. Define $D=UV,\ P=1-U^2,\ Q=1-V^2,\ E_\pm=w\pm\nu$. Linearize each complex equation and its conjugate. For $Y=(a_+,b_+,a_-,b_-)^t$ the resulting equations are
$$
 i\,\mathrm{diag}(1,-1,-1,1)Y'=
 \begin{pmatrix}
 -E_+-D & P &0 &-D\\
 Q &-E_+-D &-D &0\\
 0&-D&-E_--D& Q\\
 -D&0&P&-E_--D
 \end{pmatrix}Y+\cos(kx)(V,U,U,V)^t .
$$
At the centre $a_\pm=b_\pm$. At the remote boundary impose $b_\pm=(E_\pm\mp i\sqrt{1-E_\pm^2})a_\pm$ from the free decaying modes. Restrict to $0<\nu<1-w$. On the infinite line the integrated continuity equation fixes the nonzero-frequency charge perturbation to zero. At $\nu=0$ the code explicitly rejects this prescription. The centre reading is $\nu(a_++b_+-a_--b_-)/(4wU(0))$ for the complex amplitude of the real rate change. The two sidebands and their relative sign are essential.

Use DOP853 to propagate four homogeneous columns and one particular column on each interval. Solve the matching and endpoint equations together. The coarse calculation uses six intervals of length $4/s$ and relative tolerance $2\times10^{-12}$. The finer one uses twelve of length $3/s$ at $5\times10^{-14}$. Absolute tolerances are a tenth as large. The free outer condition neglects exponentially small source terms. These resolution changes give empirical errors.

* On the diagonal, use the four static angles above and $k=0.02,0.04,0.08,0.16$. The worst real departure is at 1.30 and 0.02. Imaginary leakage stays below $1.43\times10^{-12}$ on this finer grid.
* The tangent and neighbouring slopes use the original decimals 1.29877495384 and 0.2659597554. At 0.16 and 0.08 the signed tangent differences from the [phase-rate solve](clock_directions_results.json) are $+1.38\times10^{-12}$ and $+1.00\times10^{-12}$. Slopes 0.24 and 0.29 give opposite signs. The ordinary and 1.30 controls retain much larger differences.
* For uniform forcing use the implicit partner rounded to binary64. Extrapolate $\Delta\chi/\nu^4$ to zero by degree-four interpolation in $\nu^2$ at five equally spaced frequencies. Halving the window to 0.01–0.03 **worsens** the estimate to 39.02400442. Small absolute rate errors become large after division by $\nu^4$. Neither estimate supplies the analytic sign.
* Direct log quadrature before the polylogarithm expansion agrees within $6\times10^{-14}$ at eight angles. A separate [four-row recursion](moment_response.py) on the original, printed, 1.30 and 0.50/1.00 pairs checks both individual clocks through fourth order, including the mixed term $-T-J$. The largest discrepancy across the three length/order settings (192/96, 384/144, 384/208) is below $1.4\times10^{-11}$. The original [bad static endpoint](frequency.md#boundary-correction-after-the-first-run) remains a regression control.

## Which response does the force predict?

At fixed physical range $L$, the same source weight is applied in the field for the clock and in the gradient for translation. The [Maxwell relation](clock_mechanics.md#1-one-energy-two-derivatives) gives $C_L=R_L+\tan(a)\partial_a R_L$. Across $L=32,64,128$ and all three printed angles this agrees with both [stationary tangents](moment_tangent_results.json) to within $1.2\times10^{-12}$. Using $R_L$ as the clock reading misses every entry by at least $9.5\times10^{-5}$. Omitting the field dependence of the binding potential retains the derivative relation within $10^{-12}$ but changes the uniform clock responses to 0.872, 0.839 and 0.798. Unit response requires the correct physical source.

| Partner of 0.60 | $\Delta K$ | $\Delta B$ | Signed $\Delta R_{64}$ |
|---|---:|---:|---:|
| 0.85 | +0.47343105 | −0.58012837 | −0.000141676220 |
| Exact root | 0 | −0.93273942 | −0.000227775654 |
| 1.29877495384 | $-1.14801\times10^{-11}$ | −0.93273942 | −0.000227775654 |
| 1.30 | −0.00571822 | −0.93331525 | −0.000227916249 |
| 1.40 | −0.79021833 | −0.97753292 | −0.000238712525 |

Both unmatched partners beyond the exact match increase the gap further. The 60.77% comparison selects two partners at different distances from the first angle. The [ordering theorem](clock_mechanics.md#3-classification-on-the-bare-branch) explains the sign for every pair. No motion of a tracked density maximum or fall of an experimental body is inferred.

## How much tuning is needed?

At an exact match the quartic coefficient for a fixed slope $r=\nu/k$ is $(r^2-1)(Ar^2-\Delta J)$. At $r_0$ its derivative is $2Ar_0(r_0^2-1)\ne0$. To retain order $2n+6$ near the truncated path at fixed charges, an independent slope error must be $O(k^{2n+2})$. At fixed path the [charge error](extended_clocks.md#32-a-preparation-limit-for-every-distinct-matched-pair) must be $O(k^{2n+4})$. These are separate perturbations. Correlated errors can compensate.

As a physical control, superpose two weak terms at the same $k$, one along the printed tangent and one at slope 0.24 with relative amplitude 0.01. The observable is long-time RMS of the linear rate difference per unit first drive. Distinct frequencies make the cross term average to zero, giving $\sqrt{(d_1^2+d_2^2)/2}$ with the second coefficient already weighted. The [second reduction](clock_bounds_results.json) uses the archived signed responses at length 384. It retains the original resolution rule on each unweighted coefficient.

| $k$ | Tangent $d_1$ | Second tone $d_2$ | Pure halving factor | Two-tone halving factor |
|---:|---:|---:|---:|---:|
| 0.16 | −4.63105e−5 | +2.81012e−6 | — | — |
| 0.08 | −7.03573e−7 | +1.92375e−7 | 65.82 | 63.61 |
| 0.04 | −1.09192e−8 | +1.22808e−8 | 64.43 | 44.39 |
| 0.02 | −1.70325e−10 | +7.71552e−10 | 64.11 | 20.80 |
| 0.01 | −2.66187e−12 | +4.82845e−11 | 63.99 | 16.34 |
| 0.005 | unresolved | +3.01873e−12 | — | — |
| 0.0025 | unresolved | +1.88651e−13 | — | — |

Here each ratio compares the preceding row to the current one. At exact tuning the off-path term is quartic and eventually dominates a sixth-order tangent response. The printed pair itself has a residual quadratic term. The limiting argument for the exact pair cannot be extended to arbitrarily small wavenumber using rounded inputs. Finite observation windows, free launches, feedback and nonlinear mixing require separate tests.

## Physical dependencies and scope

| Role | Kept fixed | What this check establishes |
|---|---|---|
| Law | Classical cubic Thirring dynamics on a line, prescribed positive mass, unit conversion scale and common limiting speed | The metric is a reformulation of a supplied field. Its source remains unspecified. |
| State | Centred even rest profile, independently conserved charges, decaying forced solution without free modes | A second zero exists for distinct equal-$K$ preparations. The initial-value problem can differ. |
| Apparatus and calibration | Ideal unwrapped local port-sum phase derivative, divided by each wave’s own rest frequency | The calculation predicts a local rate. No physical phase reference, decoder or finite-error timekeeper is derived. |
| Translation | Fixed support convention, common source, isolated stress balance and inertia $E$ | $B$ and $R_L$ concern normalized weak translation. Other inertia conventions change their conversion to clock response. |
| Corrections and limits | Same physical range and wavenumber, weak amplitude, derivative expansion near zero, both cutoffs, charge and slope tolerances | The fourth coefficient no longer needs a numerical fit. The full forced response, transients and convergence radius remain independent questions. |

This advances a mathematical check of the specified dynamics. No measured GR/SR comparison, withheld experimental transfer, historical score or verified removal of a physical assumption changes.
