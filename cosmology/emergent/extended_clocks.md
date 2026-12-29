# How Extended Clocks Measure Spacetime

## Conformal covariance and tidal response in the massive Thirring model

[Illustrated article](extended-clocks/README.md) · [PDF](extended-clocks/How-Extended-Clocks-Measure-Spacetime.pdf) · [Prediction ledger](extended-clocks/record.md)

Research record · 24 December 2026 · [Fourth-order extension, 26 December](clock_fourth.md) · [Analytical derivations](moment_response.md) · [Analytic appendix](analytic_response.md) · [Frozen tests](extended_forecast.md) · [Precision and self-field predictions](scale_forecast.md) · [Evidence and reproduction](runs.md#common-scale-and-matter-release) · [Paper II](reciprocal_geometry.md) · [Paper III](operational_binding.md)

[Guide for independent review](clock_review.md) · Scope, proof dependencies, counterexamples and separate numerical checks

### Abstract

Classical conformal covariance in two spacetime dimensions makes a positive mass prescribed in flat space equivalent to unit mass in a prescribed metric. This accounts for the leading proper-time response of small, calibrated Thirring clocks. The tidal correction $K R/2$ depends on the clock. A Maxwell relation for stationary charged waves identifies $K$ as the charge derivative of the force moment divided by the carrier frequency. In this family every distinct pair with equal $K$ differs in mechanical size response. For the decaying, centred linear response we derive the static transform and a closed form for the fourth temporal coefficient. The [elementary sign proof](clock_signs.md) and [analytic continuation near zero](clock_bridge.md) give a second local curve of zeros for every distinct matched pair. High orders require fine tuning. The original prescribed histories retain a spatial sign reversal, finite radar growth and a detector-size limitation on the matched pair.

### 1. Which time does the instrument measure?

The massless classical Thirring equation is conformally covariant in $1+1$ dimensions. To see the consequence for a mass term, choose the conformal frame of $g=m^2\eta$, $m=e^\sigma>0$. For the massless Dirac operator with spin connection,
$$
 \not D_g=m^{-1}\big(\not D_\eta+\tfrac12\gamma^\mu\partial_\mu\sigma\big),
 \qquad
 \not D_g(m^{-1/2}\psi)=m^{-3/2}\not D_\eta\psi .
$$
Each spinor in the local-frame cubic current term contributes $m^{-1/2}$ as well. A unit mass times $m^{-1/2}\psi$ therefore becomes $m\psi$ after multiplication by $m^{3/2}$. Equivalently, on $p=t+x,\ q=t-x$ the unit-mass equation minimally coupled to $ds^2=m^2dp\,dq$ gives the flat equations below. The spatial volume factor $m$ cancels the spinor density weight $m^{-1}$ in the charge. The real spinor rescaling preserves phase in this frame.

For two noninterfering species with separately conserved $Q_i=4a_i$, set the propagation speed and nonlinearity to one. Each obeys

$$
 i(\partial_t+\partial_x)u=mv-|v|^2u,\qquad
 i(\partial_t-\partial_x)v=mu-|u|^2v .
$$

The same positive mass coefficient $m=e^\sigma$ acts on both species. At unit mass, $E_i=4\sin a_i$ and $\omega_i=\cos a_i$ for $0<a_i<\pi/2$. The clock is the unwrapped negative phase of $u+v$ at the common symmetry centre. Write $y_i=-\partial_t\arg(u_i+v_i)/\omega_i$. Harmonic susceptibilities refer to the response of $y_B-y_A$ per unit drive about unit mass. The historical pulse studies reverse the order when integrating time.

Along the fixed symmetry centre $d\tau=m(t,0)\,dt$. Agreement at zeroth derivative order is the local proper-time limit of this covariant coupling. It is the expected equivalence-principle behaviour for these ideal small clocks. Arbitrary positive $m$ admits the metric description. Flattening that metric by coordinates requires an additional condition.
If $\sigma=[F(p)+G(q)]/2$, the changes $U'=e^F,\ V'=e^G$ give $ds^2=dU\,dV$. In the matter equations the simultaneous replacements $u=\sqrt{V'}\,u_0,\ v=\sqrt{U'}\,v_0$ transform the derivative, mass and cubic terms with identical weights within each equation. This proves an exact statement for prescribed mass. With $F=G$ and equal primitives the centre stays fixed. Both normalized central rates equal $m(t,0)$ on the transformed solution, at finite amplitude. General initial data can excite additional motion.

With the convention $R=-2e^{-2\sigma}(\partial_t^2-\partial_x^2)\sigma$, zero curvature is precisely the local condition for this removal. In an even slowly varying field choose $U'(p)=m(p,0)$ and $V'(q)=m(q,0)$. The remaining log mass at the centre vanishes together with its first derivatives, and its spatial second derivative in the new coordinates is $R/2$. Thus $K$ is the **tidal response coefficient of the clock rate**, the counterpart of the mechanical size coefficient $B$. For the regular centred solution $y_i/m-1\simeq K_i R/2$ to leading derivative order. In particular
$$
 y_B-y_A\simeq m\,\Delta K\,R/2,\qquad
 y_B/y_A-1\simeq \Delta K\,R/2.
$$
The two expressions use different calibrations. The second applies to a local fractional ratio. An integrated cycle measurement requires integrating the two phase rates and applying the specified initial normalization. These statements assume a localized, regular response with negligible free excitation. They do not determine the equation for the scalar, give a spacetime field equation in higher dimensions, or establish that a computational budget produces the metric.

### 2. A finite-wavelength zero

A [Maxwell relation](clock_mechanics.md#1-one-energy-two-derivatives) fixes the static response in any spatial dimension. Along a smooth constrained family with energy $\mathcal E(Q,\lambda)$ and conjugate frequency $\omega=\partial_Q\mathcal E$, a static perturbation $\lambda w$ gives
$$
  \partial_\lambda\omega=\partial_Q(\partial_\lambda\mathcal E)
   =\partial_Q\int j(\mathbf x)w(\mathbf x)\,d^d x .
$$
Use the same centre, charge convention, length scale, boundary work and source for both derivatives. The overlap gives the negative force per unit gradient when the applied gradient has shape $w$. The clock reads its charge derivative when the field itself has that shape. The translation approximation and the stationary identity have different hypotheses.

For the stationary unit-mass state the scalar source is $2\operatorname{Re}(u^*v)=\partial_x^2\ln[\cosh(2x\sin a)+\cos a]$. Its even transform and the susceptibility at fixed charge and centre are
$$
 {\cal S}_a(k)=2\pi k\frac{\cosh(az)}{\sinh(\pi z)},\qquad
 z=\frac{k}{2\sin a},\qquad
 \chi_a(0,k)=\frac{\partial_a{\cal S}_a(k)}{4\cos a}.
$$
The limit is ${\cal S}_a(0)=4\sin a$. Differentiation holds physical k fixed. The [first note](moment_response.md) derives the transform by contour integration and the frequency response by the fixed-charge first variation. The author's independent derivation reproduces that expression. The new comparison tests its consequences.

At $a_A=0.60,\ a_B=0.85$, the [direct fixed-charge solution](clock_directions_results.json) gives a zero at $k=0.57029589458358$, wavelength $11.017412832276$, with both responses $1.232110536964$. At the supplied decimal 0.570295894584 the signed difference is $+1.35\times10^{-13}$. The independent finite-offset check agrees in the individual responses to $2.64\times10^{-9}$ there. This is a linear cancellation. It does not imply equality at finite amplitude.

| k | Signed static response B minus A |
|---:|---:|
| 0.10 | −0.004508816 |
| 0.30 | −0.026419429 |
| 0.50 | −0.018221917 |
| 0.60 | +0.010320352 |
| 0.75 | +0.083716626 |
| 1.00 | +0.253348382 |
| 2.00 | +0.590209882 |

### 3. From the second moment to a second cancellation direction

Expanding the transform gives the signed static terms $1-K(a)k^2+J(a)k^4+\cdots$, where
$$
 I_2=(\pi^2/3-a^2)/\sin a,\qquad K=I_2'(a)/(8\cos a),
$$
$$
 J(a)=\frac1{16\cos a}\frac{d}{da}
 \left(\frac{a^4/24-\pi^2a^2/12+7\pi^4/360}{\sin^3 a}\right).
$$
With $u=\nu^2,\ v=k^2$ now denoting spectral variables, the [centred forced linear problem](moment_response.md#why-the-coefficients-have-opposite-signs) gives a locally analytic difference. The exact coordinate identity forces it to vanish on the diagonal. Consequently
$$
 \Delta\chi=(u-v)\{\Delta K+A u-\Delta J\,v+O((u+v)^2)\}.
$$
The [closed form](clock_fourth.md#3-closed-form) computes $A=T(a_2)-T(a_1)$ from single-clock dynamics. The original pair has $\Delta K=0.47343104938169$. The supplied decimal 1.29877495384 leaves $\Delta K\simeq-1.1480\times10^{-11}$. For the exact second root of $K(a_2)=K(0.60)$, the [interval calculation](clock_fourth_results.json) gives $A\simeq39.02501904335580$, $\Delta J\simeq2.76041878054391$ and $r_0=\sqrt{\Delta J/A}\simeq0.26595975542543217$. The model permits cancellation of the quartic term on this particular monochromatic path.

**Prospective result.** The [direct experiment](clock_directions.md) used the supplied decimals for angle and slope $r=0.2659597554$. The table gives raw signed responses at length 384 and order 208. The ratio uses this row divided by the reading at half k.

| k | Response | Suppression at half k |
|---:|---:|---:|
| 0.16 | −4.63105 × 10⁻⁵ | 65.82 |
| 0.08 | −7.03573 × 10⁻⁷ | 64.43 |
| 0.04 | −1.09192 × 10⁻⁸ | 64.11 |
| 0.02 | −1.70325 × 10⁻¹⁰ | 63.99 |
| 0.01 | −2.66187 × 10⁻¹² | unresolved |

At 0.02 the shorter domain gives 63.98. The same matched pair gives 15.99 on the static direction and 15.98 at slope 0.24. The original pair gives about fourfold suppression along the predicted direction. Independent Taylor recursion gives the matched sixth coefficient about −2.65989243. For the supplied rounded inputs the residual quadratic and quartic coefficients are about $1.07\times10^{-11}$ and $4.89\times10^{-10}$. Sixth order describes the resolved range. An asymptotic statement through arbitrarily small k needs the mathematical equalities.

### 3.1 Mechanical consequence of matching two clock coefficients

Take the same centre and constrained stationary source in the clock and force problems. When the translational inertia is E, write $B=I_2/(2E)$. Then
$$
 K=\frac{d(EB)}{dE}=B+\tan a\,B'(a),\qquad B=\frac{\pi^2/3-a^2}{8\sin^2a}.
$$
The [classification and proof](clock_mechanics.md) show that K is strictly concave, diverges to minus infinity at both endpoints and takes each value below its maximum twice. B is strictly decreasing. Thus any unequal pair with the same K necessarily differs in its first mechanical size correction. The normalized integral for a weak exponential gradient remains strictly ordered at every finite range where both integrals exist. Two stationary measures of an extended object can therefore give different answers about its equivalence to another.

With the first angle fixed at 0.60, changing the partner from 0.85 to 1.29877495384 raises the magnitude of the force gap at range 64 from 0.0001416762 to 0.0002277757, about 60.77%. The second partner lies farther along a strictly decreasing force curve. Even the unmatched 1.30 and 1.40 give larger gaps. The [controlled comparison](clock_fourth_checks.md#which-response-does-the-force-predict) checks the [original stationary calculation](crossed_findings.md#1-derivatives-measured-two-ways). The theorem requires a nonzero mechanical difference at any distinct match. No universal percentage follows. The dressed extension requires the full source and has different coefficients.

### 3.2 A preparation limit for every distinct matched pair

**Proposition.** Choose any $a_1<a_2$ in the bare interval and let h denote a common additive change in each **charge**, between preparations. Then
$$
 D(h)=K(a_2+h/4)-K(a_1+h/4)
$$
is strictly decreasing throughout its domain $-4a_1<h<2\pi-4a_2$. It has exactly one zero there. At that zero the two individual derivatives with respect to h have opposite signs.

*Proof.* The [strict concavity proof](clock_mechanics.md#3-classification-on-the-bare-branch) gives $K''<0$, hence $4D'(h)=K'(a_2+h/4)-K'(a_1+h/4)<0$. At the lower endpoint the first clock's coefficient diverges to minus infinity while the second remains finite. At the upper endpoint the second diverges instead. The zero is unique. The mean value theorem between the matched angles places the unique maximum strictly between them. This proves the sign assertion and rules out stationarity of the match under any common additive shift. Even independent small increases of both charges move the two coefficients apart to first order. This concerns separately prepared states with conserved charges during each experiment.

For the .60 pair the implicit matching angle starts at 1.298774953837527682. At the author's printed second angle 1.2987749538375275 the residual $D(0)$ is $8.46\times10^{-16}$. The derivatives at the printed pair are +0.885608994769 and −1.160866255070. Their difference is −2.046475249839. The [supplied numerical prediction](turning_forecast.md) missed the [nine-place test](charge_shift_first.txt). A separate [centred difference](turn_review_results.json) with charge step $10^{-18}$ agrees with the analytic derivatives within $1.2\times10^{-36}$. Independent stationary profiles and a fixed-charge perturbation give the following checks.

| Added charge h | Measured $K_2-K_1$ | First-order forecast |
|---:|---:|---:|
| .001 | −.00204709090 | −.00204648 |
| .0001 | −.00020465368 | −.000204648 |
| .00001 | −.00002046483 | −.0000204648 |
| .000001 | −.00000204649 | −.00000204648 |

The numerical stationary differences have a nearly constant offset of about $-1.52\times10^{-11}$ against the full nonlinear formula on this grid. Signs and the leading slope are resolved. At the smallest shift the stationary solver cannot distinguish the quadratic remainder from this offset. The extra digits of the slope above come from differentiating the analytic expression.

For an exact match and coefficients smooth in charge, a uniform weak drive gives
$$
 \Delta\chi=D'(0)h\nu^2+A\nu^4+
 O(h^2\nu^2+|h|\nu^4+\nu^6).
$$
Here $A\simeq39.02501904>0$. Equal magnitudes occur near $\nu=0.228998\sqrt{|h|}$. Only positive h makes the terms oppose one another. The [signed shooting tests](charge_shift_results.json) find opposite signs at .95 and 1.05 times the forecast scale for each positive shift. All five sampled frequencies for each negative shift give positive responses. These tests use the printed angle and two precision settings.

Thus a preparation error $h=O(\nu^2)$ can preserve fourth-order magnitude, while $h=o(\nu^2)$ preserves the unperturbed coefficient. More generally on the non-null truncated curve below, keeping the direction fixed at its nominal prescription, the extra term starts at $(r_0^2-1)D'(0)h k^2$. With uniform smooth dependence on charge, retaining order $2n+6$ requires $h=O(k^{2n+4})$ near the match. The exact coordinate cancellation at $\nu=k$ is independent of this preparation tolerance.

### 4. A curve of clock agreement

**Proposition.** Choose any $0<a_1<a_2<\pi/2$ with $\Delta K=0$ on the bare branch. For the prescribed, centred and fixed-charge linear problem the [fourth-order theorem](clock_fourth.md#4-a-one-angle-criterion-for-every-pair) gives $0<\Delta J<A$. There is a second local analytic branch of zeros with $u=(\Delta J/A)v+O(v^2)$. Its positive frequency slope $r(k)=\nu/k$ is analytic in $k^2$. Truncation after $k^{2n}$ gives $\Delta\chi=O(k^{2n+6})$ for every $n\ge0$.

**Proof.** The [appendix](analytic_response.md) proves local analyticity by bounding the inverse of the augmented zero-frequency operator after fixing translation, phase and charge. It specifies a neighbourhood below the first continuum threshold. Divide by $u-v$, extending the quotient analytically across the diagonal by integrating the u derivative along the segment from $(v,v)$ to $(u,v)$. Set $u=r^2z,\ v=z$. The quotient now has a factor z. Removing it gives $Ar^2-\Delta J+O(z)$ with nonzero r derivative at the positive root $r_0$. The implicit function theorem supplies the distinct positive branch. Truncation leaves an error $O(z^{n+1})$ in r. Restoring $z^2(r^2-1)$ gives the claimed order. The first possible coefficient is $-2Ar_0(r_0^2-1)r_{2n+2}$, so an exact leading order requires a nonzero omitted coefficient.

This high-order suppression is a fine-tuned property of the model. A fixed slope error near $r_0$ generally leaves a quartic term, and a charge mismatch restores a quadratic term away from the diagonal. In the [two-tone control](clock_fourth_checks.md#how-much-tuning-is-needed), an extra 1% drive at slope 0.24 reduces the last resolved halving factor from 63.99 to 16.34. Linear superposition would preserve cancellation if every component lay on a zero. The result gives no such guarantee for an arbitrary spectrum or finite-amplitude mixing.

On the exact equal-K branch let $r_0=\sqrt{\Delta J/A}$ and $c_6$ be the sixth coefficient on its tangent. Substituting $r=r_0+\alpha k^2$ into the quartic term gives
$$
 \alpha=-\frac{c_6}{2r_0(r_0^2-1)A}.
$$
The [follow-up forecast](clock_branch.md) used $\alpha=-0.13789078948$ from the earlier recursion before locating finite-k zeros. At k = 0.08 the predicted slope was 0.2650772544. A separate solve found 0.2650773588. The direct discrepancy changed from $-7.04\times10^{-7}$ along the tangent to $+8.31\times10^{-11}$ along the corrected path. At k = 0.04 the corrected reading is below the resolution criterion. The [measurements](clock_branch_results.json) support the direction correction. They do not resolve a limiting factor of 256. The curved branch cancels a particular pair in linear response. The diagonal cancellation is an exact finite-amplitude property of transformed bare solutions.

### 4.1 Independent precision and curvature tests

The [decimal shooting method](clock_digits.md) avoids subtracting two binary64 solutions. At k = 0.01 the originally printed curved direction gives $+4.08252\times10^{-18}$ for the implicit angle solving the exact matching equation. Using the printed angle on this same path gives $+1.07088\times10^{-15}$. The estimated local curve is
$$
 r(k)\simeq 0.26595975542543217-0.13789078947762305\,k^2
             +0.002108015\,k^4.
$$
Keep the full coefficients in the [numerical record](clock_digits_results.json) for reproduction. For $r-r_{\rm root}=O(k^{2j})$, the nonzero transverse derivative of the quartic term gives a difference of order $k^{4+2j}$. A [test on five new wavelengths](clock_path_order.md) gives final halving factors 256.366 through the second slope coefficient and 1024.043 through the third. The values for the third coefficient were inferred from the previous wavelengths. These are finite-range checks with resolution controls. Rounding will eventually restore a lower order.

The [equal curvature experiment](scale_findings.md#2-same-curvature-at-the-central-event) compares opposite cosine perturbations in time and space with offsets matching central mass. At k = 0.0025 the two ordinary contrasts per unit drive are $2.96027\times10^{-6}$ and $2.95885\times10^{-6}$. The residual scales as the fourth power over the small-k range. The matched pair resolves a fourth-order distinction directly. This supports the leading local law, with additional structural dependence beyond it.

### 5. The spatial reversal as a test of the full transform

With the original mass field expanded in cosines about the common centre, use $k/(\ell M)$ in the susceptibility for spatial stretch $\ell$ and instantaneous central mass M. Integrate the predicted frequencies over the same emission intervals as the [stationary profiles](spatial_history.md). No rate coefficient or peak time was fitted. The prediction uses the regenerated scalar history and requires no evolution of the test clocks. The original source itself evolved reciprocally.

| Spatial stretch | Local curvature peak, ppm | Full spectrum peak, ppm | Equilibrium peak, ppm |
|---:|---:|---:|---:|
| 1 | +653.190 | −190.654 | −193.501 |
| 2 | +163.298 | +60.839 | +54.568 |
| 4 | +40.824 | +29.035 | +28.300 |
| 8 | +10.206 | +9.220 | +9.158 |
| 16 | +2.552 | +2.483 | +2.479 |
| 32 | +0.638 | +0.63348 | +0.63321 |
| 64 | +0.15947 | +0.15919 | +0.15918 |

All rows here use the original quarter-unit sampling and 96 source cells per unit. On fixed slow cycle 38 the low and high bands relative to the predicted crossing contribute +22.93 and −213.58 ppm at 1×. At 2× they contribute +31.78 and −19.27 ppm. Their sum changes sign from −190.65 to +12.51 ppm. The independent profiles give −193.50 and +10.04 ppm on these same windows. The sign reversal survives fixing the observation stage. Extending the spatial scale reduces the contribution above the crossing. The signed Fourier amplitudes and the two clocks' common calibration both matter.

The [reconstruction](form_history.md) reduces the RMS error on the original autonomous windows from 86.26 to 21.96 ppm at 1×, and from 11.54 to 2.87 ppm at 2×. The complete transform captures the reversal but leaves a measurable error in this finite spatial contrast.

The author's 64× extrapolation was +0.15908 ppm. At the original cadence the solved peak is +0.1591775 ppm at cycle 136. At eighth- and sixteenth-unit sampling it is +0.1596819 and +0.1597422 ppm at cycle 137. At the finest cadence fixed cycle 136 also gives +0.1597422 ppm to the displayed precision. The last sampling change is 0.0000603 ppm. The full spectrum predicts +0.1597595 ppm at this cadence. The forecast captures the sign and scale. The [numerical evidence](form_history_results.json) does not justify exact agreement with every supplied digit.

### 6. The operational limit

The [dynamic replay](replay_findings.md) stretches time as well as space. The 16× experiment gives about 0.454 ppm RMS in the mesh-extrapolated discrepancy on common emission windows while matched-path radar growth remains +2.118%. Shorter bins retain larger differences. These results concern extended clocks at a finite separation of scales. We have yet to derive such a history from a common autonomous law for matter and the scalar.

[Preparation, pulse memory and scalar feedback](extended_controls.md) test where the local interpretation survives. Their central distinction is between a particular transformed solution, the response of an ordinary instrument released into a disturbance, and a complete interacting object. The last case requires a specification of what remains fixed when the scalar range increases. The existing mechanical equality concerns passive impulse divided by translating inertia. It does not imply equality of the internal phase responses, or establish universal motion for all detectors.

![Signed phase ratios through 32 times stretch on the full ring](signed_full.svg)

**Figure 1.** Each ordinate is the signed phase ratio after calibration multiplied by the square of the stretch. [Whole-ring data](signed_full.json) give four sign changes between 4× and 8× and none on the two subsequent doublings. From 16× to 32× the normalized inner product reaches 0.99747 and the relative RMS distance falls to 8.07%. At 32× the extrapolated RMS is 0.10882 ppm with a 0.00474 ppm difference between extrapolations. The [pulse-shape checks](scale_findings.md#6-closed-pulse-shapes) test a separate, integrated observation.

The [finite detector comparison](common_findings.md) reaches 128× with 0.006945 ppm ordinary discrepancy and +2.11778% radar growth on the prescribed long path. Subtracting the prospective fourth-order contribution on signed intervals gives a final ordinary norm ratio of 3.925 and cosine 0.99914. For the matched pair one norm ratio is 7.991 but its cosine is −0.045 and 16 intervals change sign. The data cannot identify a common cubic residual. At 128× the change with detector length exceeds the matched signal. The analytic slope theorem controls monochromatic forced linear response. The replay includes broadband structure, launch transients and radiation returns.

### 7. A reciprocal extension and its limitations

Take $\sigma=b+h$ in the mass and couple h to the mass-weighted material source. To first order in the reciprocal strength, two isolated clocks matched in K can be about 9.57 times more sensitive to their own static distortions than the original pair. For two co-centred species the change in their ratio between uniform environments instead suppresses this bias. The next term is proportional to the total shared source times $\Delta K$. When this vanishes, a [cubic distance moment](shared_shift.md) enters. This explains the different calibrated scaling of the two shared pairs in the weak theory. A [comparison with fully stationary profiles](scale_findings.md#4-a-common-field-after-calibration) retains higher-order deviations.

The [mechanical equality](scalar_speed.md) in the additive theory fails for the same speed in the exponential extension with the original probe. [Paper II](reciprocal_geometry.md) derives how scaling the restoring potential together with matter restores exact equilibrium calibration on the line. At common characteristic speed it also restores equality between passive environmental charge and translating inertia. The autonomous release at zero applied probe retains the initial-condition dependence of the radar history. Connecting these two questions requires a physical source for the universal scale.

### Methods appendix · A test of scaling on signed records

On the same 29 emission intervals form $R_s=16D_{2s}-D_s$ before taking any norms. A common $s^{-4}$ coefficient disappears. If the remaining records have a leading nonzero shape $F$ times $s^{-p}$, the norm ratio should approach $2^p$, the normalized inner product should approach one and $\|R_s-2^pR_{2s}\|/\|R_s\|$ should approach zero. In the [matched experiment](common_findings.md), a ratio of 7.991 coincides with a cosine of −0.045 and 16 sign reversals. Thus the apparent cubic ratio fails the shape test on these intervals. This leaves the asymptotic signal beneath detector and preparation effects unresolved.

For independent review, check the [fixed-charge inverse and analytic neighbourhood](analytic_response.md) before applying the implicit function theorem. The key steps are the removal of the phase and translation freedoms, invertibility at zero frequency in the stated parity class, the exponential margin in the forcing, and uniqueness on the transformed branch. The neighbourhood uses an inverse norm whose numerical radius is uncertified. The [rational proof](clock_fourth.md#5-rational-certificate-for-both-inequalities) gives the signs for every distinct ordered match. The [precision comparison](scale_findings.md) tests finite wavelengths separately. The theorem assumes exact matching, a monochromatic linear drive and the decaying forced solution. The [dynamical two-field releases](dynamical_scale.md) have other initial data and independent sources of variation.
