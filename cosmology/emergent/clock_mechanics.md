# Can mechanically different clocks agree?

[Private draft I](extended_clocks.md) · [Draft II](reciprocal_geometry.md) · [Predictions](crossed_forecast.md) · [Tests and controls](crossed_findings.md) · [Runs](runs.md#clock-moments-and-crossed-returns)

**The normalized moment of the source determines the first mechanical size correction. The slope of the unnormalized moment with energy determines the corresponding stationary clock correction.** On the bare branch each achievable clock coefficient below the maximum occurs at exactly two angles. The two mechanical responses are strictly ordered, even at finite range for the incident field specified below.

## 1. One energy, two derivatives

**Proposition 1.** Let \(\mathcal E(Q,\epsilon)\) be a twice continuously differentiable stationary energy at fixed charges for a prescribed, static external perturbation \(\epsilon w(x)\). Use the same centre, fields, couplings, boundary or support work and vacuum subtraction in all derivatives. Suppose \(\partial_i\mathcal E=\omega_i\) is the recorded phase rate for charge \(Q_i\). Put \(E=\mathcal E(Q,0)>0\) and take \(\omega_i\ne0\). Let \(S_w=\partial_\epsilon\mathcal E(Q,0)=\int wj\,dx\), with j the energy derivative with respect to the external field. Let M be the independently defined translational inertia. Then
\[
 R_w=S_w/M,\qquad
 C_{i,w}=\left.\partial_\epsilon\ln|\omega_i|\right|_0
 =\frac{1}{\omega_i}\partial_i(M R_w).
\]
In particular when \(M=E\),
\[
 \boxed{C_{i,w}=R_w+\frac{E}{\omega_i}\partial_iR_w.}
\]

*Proof.* On a constrained stationary branch, the profile variation in the first variation of energy gives \(\sum_i\omega_i\,\delta Q_i\), zero for the external derivative at fixed charges. This leaves the explicit weighted source, assuming that all boundary terms are accounted for. Exchange the two energy derivatives and divide by the unperturbed frequency. The second formula follows by the product rule. Other charges, physical length scales and w remain fixed. On the infinite line one can first use compactly cut off probes if both source and differentiated source converge with the required weights. The integrals define linear coefficients. They do not require a finite, globally unbounded external mass profile to support the original equilibrium.

**Mechanical interpretation.** In a slowly applied weak field, translating the profile by X gives force \(-\int j(x)\,\partial_x b(X+x)\,dx\) to first order in the external field. For an even source take the central gradient to be \(g_0\) and the even part of the gradient to be \(g_0 w(x)\). Then the force divided by \(-g_0 M\) is \(R_w\), provided the translation is a valid collective coordinate. For a remote exponential mode with range L use \(w=\cosh(x/L)\). The corresponding centred clock experiment uses that weight in the **field**, whereas the translation experiment uses it in the **gradient**. The odd part integrates to zero at the symmetry point. This distinction is essential. The proposition itself concerns energy derivatives. It does not identify a moving peak with the translation mode or establish a real-time acceleration law.

At common characteristic speed with isolated, stress-balanced matter and its binding field, use \(M=E\). If also \(\int j=E\), the common leading response is one. When the fourth moments and their derivatives have sufficient exponential decay, expansion at large L gives
\[
 R_w=1+B/L^2+O(L^{-4}),\qquad C_{i,w}=1+K_i/L^2+O(L^{-4}),
\quad B=\frac{I_2}{2E},\quad K_i=\frac{\partial_i I_2}{2\omega_i},
\quad I_2=\int x^2j\,dx.
\]
Thus \(K_i=B+(E/\omega_i)\partial_i B\). On a regular one-charge branch this is \(K=d(EB)/dE\). The static cosine probe has the opposite sign at second order. The same argument applies separately to every even moment for which these differentiations are justified. Without unit uniform response there is a separate zeroth-order coefficient. Changing the inertial convention requires the first formula with M. A common time-dependent response needs additional dynamical hypotheses.

## 2. What universality would require

**Corollary.** On a connected regular family with all independent charge directions accessible, constant \(B=B_0\) implies constant \(K_i=B_0\). Conversely, a single constant \(K_i=K_0\) for every i and every point gives
\[
 \partial_i(EB-K_0 E)=0,\qquad B=K_0+D/E .
\]
An anchor fixing D to zero gives equivalence. A limit with \(E\to0\) and \(I_2\to0\) suffices. So does one independently established equality \(B=K_0\) at positive energy. A boundary value of E alone does not fix D. If only equality among clocks at each state is known, their common coefficient may vary with the state. Locally \(EB=f(E)\) wherever the energy gradient is regular, since its derivative along every level set vanishes. A single global function also needs control of disconnected level sets. No such conclusion follows from matching two selected charges.

More generally, on any regular one-charge interval the complete reconstruction is
\[
 B(E)=\frac{E_*B(E_*)+\int_{E_*}^{E}K(s)\,ds}{E}.
\]
The necessary independent mechanical measurement at one reference energy is explicit.

## 3. Classification on the bare branch

For \(Q=4a,\ 0<a<\pi/2\), write \(P=\pi^2/3,\ E=4\sin a\). From the [bare source](moment_response.md),
\[
 B(a)=\frac{P-a^2}{8\sin^2 a},\qquad
 K(a)=B+\tan a\,B'=-B-\frac{a}{2\sin 2a}.
\]
The numerator of B is positive and decreasing and its denominator strictly increases. In particular no pair of distinct angles can share B. Also \(I_2\sim P/a\) as \(a\downarrow0\), so the vanishing-moment endpoint in the corollary is unavailable. The wave broadens in this limit.

**Proposition 2.** K is strictly concave and tends to minus infinity at both endpoints. There is exactly one maximizing angle. Every level strictly below that maximum is achieved by exactly two angles.

*Proof.* Write \(g=a/(2\sin 2a)\). Its logarithm has positive second derivative \(4\csc^2(2a)-1/a^2\) by \(\sin(2a)<2a\), so \(g''>0\). Direct differentiation gives
\[
 8B''=\csc^2 a\left[-2+8a\cot a+(P-a^2)(2+6\cot^2 a)\right].
\]
For \(a\le\pi/4\) this is positive since \(P-a^2>1\). Above \(\pi/4\), \(B''\ge-1/2\), whereas
\[
 g''=g[4+8\cot^2(2a)-4\cot(2a)/a]\ge4g\ge2a>1/2.
\]
Hence \(K''=-(B''+g'')<0\) throughout. The two endpoint divergences and continuity complete the proof.

The [preparation corollary](extended_clocks.md#32-a-preparation-limit-for-every-distinct-matched-pair) uses strict concavity to prove that every distinct matched pair loses its match at first order in a common additive change of charge.

![The selected bare clocks have different mechanical coefficients even at equal clock coefficient](moment_pair.svg)

**Proposition 3.** For the remote exponential gradient at any finite L, the normalized bare force integral is strictly decreasing with angle wherever finite. In fact with \(z=1/(2L\sin a)<1\),
\[
 R_L(a)=\frac{\pi z}{\sin(\pi z)}\cos(az).
\]
The bare source decays as \(e^{-2|x|\sin a}\) with a positive leading coefficient in the open interval. Its Fourier transform is analytic in the corresponding open strip. Evaluate the [static form factor](moment_response.md) at \(k=i/L\) and divide by E. The first positive factor increases in z because \(\sin t-t\cos t>0\) on \(0<t<\pi\), and z decreases with angle. Meanwhile \(az=a/(2L\sin a)\) strictly increases since \(\sin a-a\cos a>0\). Its cosine is positive and strictly decreasing on this domain. Their product decreases strictly. Thus even a cancellation of the leading clock term cannot give equal finite-range force integrals for distinct bare angles. The formula concerns linear response and a specified gradient. It does not apply to arbitrary spatial shapes.

## 4. What changes with dressing

For the isolated matter-plus-h system at zero b backreaction, the external variable is b with mass \(\exp(b+h)\) and potential \(\exp(pb)\mu_h^2 h^2/(2\alpha)\). At b=0,
\[
 j=e^h\,2\operatorname{Re}(u^*v)+\frac{p\mu_h^2 h^2}{2\alpha}.
\]
The h profile and energy are included in each charge derivative. For p=2, uniform scaling and isolated stress balance give the required common leading coefficients. For p=0 the same undriven profile instead responds to a different source. This control tests the product rule in the absence of uniform universality. With a dynamical b carrying appreciable binding energy the response to an incident field requires specifying an independent external perturbation, its work and the full inertia. Neither the bare monotonicity proof nor the bare time-dependent cancellation follows for those systems.

[Stationary numerical tests](crossed_findings.md#1-derivatives-measured-two-ways) compare response to the uniform field, the quadratic probe and three finite incident ranges, through two independent linear boundary problems and a separate finite-step calculation.
