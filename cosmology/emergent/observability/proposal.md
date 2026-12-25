# Can two clocks agree at rest and move differently after the same disturbance?

Pre-registration discussion note for Martin Hajduch · 24 December 2026 · [Separate reviewer handout](review.md)

**Recommendation.** Fund one comparison with a second wave model. Ask whether an observer who knows the entire resting clock record, including the calibration, needs one more bit to predict where the wave will go. The proposed test has a sign, a time dependence and an observer who can defeat the ambiguity.

The short-time prediction below is a proposed mathematical derivation for review. This note predates the [public forecast](forecast.md). It contains no numerical result, external verification or laboratory confirmation. It leaves the released papers and the measured GR/SR comparisons unchanged.

## What survives if the original cosmology is wrong?

[Hidden Phase](https://github.com/s0m3body-github/relative-infinity-project/tree/aee5ead0a4df7960ecaddce25713525018a90c59/foundations/hidden_phase) specifies how many preparation labels a predictor needs given an instrument, tolerance and deadline. Its interval result for linear evolution is **at most four bits** for ordinary intensity windows. The nonlinear array can reach more windows as the deadline grows. The lower bound on the full phase interval and the two-sided growth law on suitable subintervals have different hypotheses.

[Extended Clocks](../clock_mechanics.md) gives a design rule. If one smooth stationary energy generates the phase rate and the response to a probe, the two derivatives commute. The identification of translational inertia with rest energy is an extra step in writing $K=d(EB)/dE$. The stronger feature of the bare example is that two charges can have equal $K$ while their mechanical coefficients are strictly ordered. A different equation might satisfy the derivative identity without admitting any distinct matched pair.

There is a calibration issue. The published angles $0.60$ and about $1.298775$ have different raw rates $\cos a$. A predictor given the exact calibration can identify the member of the pair. Even after normalization the [finite-range comparison](../crossed_findings.md#1-derivatives-measured-two-ways) gives a residual clock response of about $+1.65\times10^{-7}$ at range 64. Agreement of one Taylor coefficient leaves the actual detector question open.

The [earlier reversal experiment](../runs.md#what-the-checkpoint-determines) is a useful control. With the same matter fields and currents, different interventions on field momentum produced a half-span of 29.88561 model time units in the return to gap 20. A single answer based only on that material state incurs at least that much worst-case error on the recorded examples. The hidden variable there belongs to the surroundings. The six [failed energy controls](../runs.md#first-issue-to-resolve) still need diagnosis before explaining the source of the gain.

## A comparison that keeps the raw frequency

Take two noninteracting species with known coefficients, one occupied per trial. The instrument sees the sum of the two species' right-going amplitudes and the sum of their left-going amplitudes. It cannot resolve the species label. This is an explicit assumption about the receiver. Within the occupied sector use

$$
\begin{aligned}
i(\partial_t+\partial_x)u&=m v-(|v|^2+\lambda J)u,\\
i(\partial_t-\partial_x)v&=m u-(|u|^2-\lambda J)v,\\
\rho&=|u|^2+|v|^2,\qquad J=|u|^2-|v|^2 .
\end{aligned}
$$

The first species has $\lambda=0$, the massive Thirring equation of Paper I. The second has $\lambda=1/3$, the Kerr coupled-mode equations for a Bragg grating in common dimensionless variables. For the optical convention of [Mak, Malomed and Chu, equations 1–4](https://arxiv.org/pdf/nlin/0405036#page=4), set $u=\sqrt{3/2}\,U$, $v=-\sqrt{3/2}\,V$ and $m=\kappa$, with $U,V$ the authors' ports. The sign matters for the phase tap. The two-species arrangement and common detector are proposed here. A real instrument that exposes different gains, powers, material identity or output channels may reveal the label at once.

At rest $J=0$ pointwise. Both equations then have the same [resting solution](../extended-clocks/verify.py) on the line. Use the same angle $0<a<\pi/2$, initial phase, centre and coordinate time for both. Take $m=1$ before the switch and write

$$
U_a(x)=\frac{\sin a}{\cosh(x\sin a-ia/2)},\qquad
(u,v)=e^{-it\cos a}(U_a,\overline{U_a}),\qquad Q=\int\rho\,dx=4a .
$$

The unnormalized frequency, calibrated rate $y=-\partial_t\arg(u+v)(t,0)/\cos a$, both intensity profiles and even the complex ports agree throughout the resting history. The information withheld is which internal interaction becomes active when $J$ develops. This differs from hiding the initial phase in the original three packets.

## A signed prediction for the motion

At $t=0$ switch both preparations to the same positive mass $m=1+\delta f(x)$, where $f(x)=\tanh(x/L)$, $L>0$ and $0<|\delta|<1$. Hold it fixed. Read the centre of total charge $X=Q^{-1}\int x\rho\,dx$ in the initial rest frame. This observable includes the whole wave. A local peak or a centre of energy would require a separate calculation.

Write $\rho_0$ for the resting density, $z=\bar u v$, $r_0=\operatorname{Re}z(0,x)$ and $\Delta X=X_\lambda-X_0$, where the subscript on $X$ denotes the species coefficient. For sufficiently smooth, decaying solutions, using right derivatives at the switch, I predict

$$
\Delta X(t)=C t^4+o(t^4),\qquad
C=-\frac{\lambda\delta}{3Q}\int_{\mathbb R}
 f(x)\rho'_0(x)r_0(x)\,dx .
$$

For positive $\delta$ both initially accelerate left. The Kerr wave should lie **to the right of** the Thirring wave at sufficiently short positive times. Reversing the gradient reverses the relative displacement. The common initial acceleration alone would miss the distinction.

### Derivation to challenge

1. The port equations give $\rho_t=-J_x$ and $J_t=-\rho_x+4m\operatorname{Im}z$. In the initial equilibrium $4\operatorname{Im}z=\rho'_0$. Consequently $J_t(0^+)=\delta f\rho'_0$ and $X''(0^+)=-\delta\int f'\rho_0\,dx/Q$ for both.
2. The fields and their first time derivatives agree at the switch because $J=0$. Thus $J_{tt}$ agrees too. The first different field derivatives are $\Delta u_{tt}=i\lambda J_t u$ and $\Delta v_{tt}=-i\lambda J_t v$. These phase changes leave $\rho_{tt}$ unchanged and give $\Delta z_{tt}=-2i\lambda J_t z$.
3. Use $X'=\int J\,dx/Q$. Then $\Delta X^{(4)}(0^+)=-8\lambda\delta\int(1+\delta f)f\rho'_0r_0\,dx/Q$. The $f^2$ term integrates to zero by parity. Dividing by $4!$ gives $C$. On $x>0$ the profile has $\rho'_0<0$, $f>0$ and $r_0>0$ because $|\arg U_a|<a/2<\pi/4$. This fixes the sign.
4. Reflection in space together with exchange of the ports maps $\delta$ to $-\delta$ and preserves the central phase tap. Hence each $y(t,0)$ is even in $\delta$ wherever the tap remains readable. With smooth dependence on the drive, the difference between clock rates is $O(\delta^2)$ on a fixed short interval. This symmetry does not guarantee agreement at an assigned nonzero drive and precision.

The short-time argument uses the field equations directly. No assumption about a soliton carrying all the later momentum enters it. A finite ramp instead of a step changes the onset calculation.

## How much information does the predictor need?

The encoder knows the occupied species. The predictor knows the two equations, calibration, common prehistory, switch, detector and deadline. It receives one fixed-length message before release and no later updates. It may predict arbitrary real readings. Define

$$
D_X(T)=\sup_{0\le t\le T}|\Delta X(t)|,\qquad
D_y(T)=\sup_{0\le t\le T}|y_{1/3}(t)-y_0(t)|.
$$

For either history, zero extra bits suffice when $D\le 2\epsilon$ because the pointwise midpoint works. If $D>2\epsilon$, the triangle inequality rules out a common answer and one bit is sufficient. This is a worst-case prediction criterion. A noisy observer's probability of identifying the species requires a noise model.

The target is **zero bits for the calibrated clock history and one bit for displacement at the same deadline**. If the expansion holds, the first displacement threshold has scale $(2\epsilon_X/|C|)^{1/4}$ as $\epsilon_X$ tends to zero at fixed nonzero drive. A receiver that can resolve the species already has that bit. A growing information requirement would need a larger preparation family and a new argument.

## The funding decision

* **First month.** Give an independent reviewer the two equations, instrument definition and initial data. Request a derivation of the first unequal derivative without seeing the proposed answer. Audit the optical amplitude conversion with an experimentalist. If physical calibration discloses the label, retain only the mathematical instrument claim.
* **Second month.** Before any test, independently fix the detector tolerances, sample times, finite aperture, field-switch precision, error bounds and allowed range of $t$. Timestamp the signed prediction and scoring rule publicly with the owner's approval. Keep the instantaneous step and laboratory ramp separate.
* **Third month.** Use a separately written evolution and compare $\Delta X/t^4$ with the integral of the initial profile. Include opposite gradients, zero drive, identical species, perturbed preparations, mesh and domain changes, and a receiver that sees the label. Report lost phase taps. Test the clock and motion histories on the same samples.

Count a resolved separation only when $\widehat D_y+U_y\le 2\epsilon_y$ and $\widehat D_X-U_X>2\epsilon_X$, with hats denoting estimates and $U$ covering the error on each difference, including sampling if claiming continuous histories. A resolved opposite sign or incompatible leading coefficient in the short-time limit challenges the derivation. A clock that distinguishes the species too soon defeats the proposed measurement at those settings. Overlapping error bounds leave it unresolved. The optical analogue still needs an independently calibrated apparatus model and predictions in physical units.
