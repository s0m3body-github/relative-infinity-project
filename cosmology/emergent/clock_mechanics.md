# Can mechanically different clocks agree?

[Clock manuscript](extended_clocks.md) · [Draft II](reciprocal_geometry.md) · [Predictions](crossed_forecast.md) · [Tests and controls](crossed_findings.md) · [Runs](runs.md#clock-moments-and-crossed-returns)

**A Maxwell relation for charged solitary waves.** The field derivative of stationary energy gives the source overlap. The charge derivative of the same overlap gives the change in phase rate. This relation works in any spatial dimension. Identifying a force requires a translation experiment. Identifying a tidal clock response requires the geometry and dynamics of the model.

## 1. One energy, two derivatives

**Proposition 1.** In any spatial dimension let $\mathcal E(Q_1,\ldots,Q_n,\lambda)$ be the $C^2$ constrained energy of a regular stationary family in a prescribed static perturbation $\lambda w(\mathbf x)$. Assume the clock reads a frequency conjugate to its charge, $\omega_i=\partial_{Q_i}\mathcal E\ne0$. Other charges, physical units, centre, orientation, support work, couplings and vacuum subtraction are held fixed. The Maxwell relation is
$$
 \boxed{\partial_\lambda\omega_i
   =\partial_{Q_i}S_w,\qquad
 S_w=\partial_\lambda\mathcal E
    =\int_{\mathbb R^d} w(\mathbf x)\,j(\mathbf x)\,d^d x .}
$$
Here $j$ is the explicit energy derivative with respect to the applied field, with any surface contributions included in the overlap. If the external parameter is a displacement $X_\alpha$, the conjugate force is $F_\alpha=-\partial_{X_\alpha}\mathcal E$, hence $\partial_{X_\alpha}\omega_i=-\partial_{Q_i}F_\alpha$. For a general field parameter $S_w$ is a generalized energy derivative. It acquires a force interpretation with the matching gradient below.

Put $E=\mathcal E(Q,0)>0$ and let $M$ be the translational inertia in the chosen direction. At zero field define
$$
 R_w=S_w/M,\qquad
 C_{i,w}=\left.\partial_\lambda\ln|\omega_i|\right|_0
 =\frac{1}{\omega_i}\partial_i(M R_w).
$$
In particular when $M=E$,
$$
 \boxed{C_{i,w}=R_w+\frac{E}{\omega_i}\partial_iR_w.}
$$

*Proof.* Write the Hamiltonian as $\mathcal H[\psi,\lambda]$ and take charges with no explicit $\lambda$ dependence. Stationarity gives $D_\psi\mathcal H=\sum_i\omega_iD_\psi Q_i$, including the work of any constraints. Along the branch the implicit profile variation contributes $\sum_i\omega_i\,dQ_i$, zero for a field variation at fixed charges. Thus $d\mathcal E=\sum_i\omega_i\,dQ_i+S_w\,d\lambda$. Equality of mixed partials proves the identity. If the charges themselves depend explicitly on the field, subtract $\sum_i\omega_i\partial_\lambda Q_i|_\psi$ from the explicit energy derivative. Keep the physical probe fixed. For growing weights take compact cutoffs first and pass to the limit under integrable bounds for the source and its charge derivatives.

**Mechanical interpretation.** Translating the source by $\mathbf X$ in a weak applied field $b$ gives
$$
 F_\alpha=-\int j(\mathbf x)\,\partial_\alpha b(\mathbf X+\mathbf x)\,d^d x
$$
to first order, when translation is a valid collective coordinate. For a reflection-symmetric source, choose the even part of the gradient to be $g_0 w$. Then $F_\alpha/(-g_0 M)=R_w$. The clock probe uses $w$ in the **field** and the force probe uses $w$ in its **gradient**. With $w=x_\alpha x_\beta/2$, the unnormalized moment is $I_{\alpha\beta}/2=\int x_\alpha x_\beta j\,d^d x/2$. For isotropic inertia $M=E$, the mechanical tensor $B_{\alpha\beta}=I_{\alpha\beta}/(2E)$ and clock tensor $K_{i,\alpha\beta}=\partial_{Q_i}(E B_{\alpha\beta})/\omega_i$ obey the identity component by component. The reduction to a scalar curvature response uses the [two-dimensional spacetime and centred preparation](extended_clocks.md#1-which-time-does-the-instrument-measure).

For comparison, [Nogami, Toyama and Zhao (1995)](https://doi.org/10.1088/0305-4470/28/5/025) attribute deviations of a nonlinear Dirac centroid in a general external potential to finite size. [Mertens et al. (2012)](https://doi.org/10.1103/PhysRevE.86.046602) vary position, width and phase in a collective-coordinate approximation for a scalar self-interaction with electromagnetic forcing. [Fröhlich, Gustafson, Jonsson and Sigal (2004)](https://doi.org/10.1007/s00220-004-1128-1) control effective motion for a class of nonlinear Schrödinger equations. Here the exact stationary derivative compares a phase reading with the source of a weak translational force. A trajectory theorem for a time-dependent Thirring wave would require separate control of deformations and radiation.

On the line choose $w=\cosh(x/L)$, keeping $L$ fixed.

At common characteristic speed with isolated, stress-balanced matter and its binding field, use $M=E$. If also $\int j=E$, the common leading response is one. When the fourth moments and their derivatives have sufficient exponential decay, expansion at large L gives
$$
 R_w=1+B/L^2+O(L^{-4}),\qquad C_{i,w}=1+K_i/L^2+O(L^{-4}),
\quad B=\frac{I_2}{2E},\quad K_i=\frac{\partial_i I_2}{2\omega_i},
\quad I_2=\int x^2j\,dx.
$$
Thus $K_i=B+(E/\omega_i)\partial_i B$. On a regular one-charge branch this is $K=d(EB)/dE$. The static cosine probe has the opposite sign at second order. The same argument applies separately to every even moment for which these differentiations are justified. Without unit uniform response there is a separate zeroth-order coefficient. Changing the inertial convention requires the first formula with M. A common time-dependent response needs additional dynamical hypotheses.

The [finite-range check](clock_fourth_checks.md#which-response-does-the-force-predict) compares $C_L=R_L+\tan(a)\partial_a R_L$ with both independent stationary tangents. Substituting $R_L$ alone fails all nine checks. Omitting the field dependence of the binding potential breaks uniform calibration while preserving the mixed derivative.

## 2. What universality would require

**Corollary.** On a connected regular family with all independent charge directions accessible, constant $B=B_0$ implies constant $K_i=B_0$. Conversely, a single constant $K_i=K_0$ for every i and every point gives
$$
 \partial_i(EB-K_0 E)=0,\qquad B=K_0+D/E .
$$
An anchor fixing D to zero gives equivalence. A limit with $E\to0$ and $I_2\to0$ suffices. So does one independently established equality $B=K_0$ at positive energy. A boundary value of E alone does not fix D. If only equality among clocks at each state is known, their common coefficient may vary with the state. Locally $EB=f(E)$ wherever the energy gradient is regular, since its derivative along every level set vanishes. A single global function also needs control of disconnected level sets. No such conclusion follows from matching two selected charges.

More generally, on any regular one-charge interval the complete reconstruction is
$$
 B(E)=\frac{E_*B(E_*)+\int_{E_*}^{E}K(s)\,ds}{E}.
$$
The necessary independent mechanical measurement at one reference energy is explicit.

## 3. Classification on the bare branch

For $Q=4a,\ 0<a<\pi/2$, write $P=\pi^2/3,\ E=4\sin a$. From the [bare source](moment_response.md),
$$
 B(a)=\frac{P-a^2}{8\sin^2 a},\qquad
 K(a)=B+\tan a\,B'=-B-\frac{a}{2\sin 2a}.
$$
The numerator of B is positive and decreasing and its denominator strictly increases. In particular no pair of distinct angles can share B. Also $I_2\sim P/a$ as $a\downarrow0$, so the vanishing-moment endpoint in the corollary is unavailable. The wave broadens in this limit.

**Proposition 2.** K is strictly concave and tends to minus infinity at both endpoints. There is exactly one maximizing angle. Every level strictly below that maximum is achieved by exactly two angles.

*Proof.* Write $g=a/(2\sin 2a)$. Its logarithm has positive second derivative $4\csc^2(2a)-1/a^2$ by $\sin(2a)<2a$, so $g''>0$. Direct differentiation gives
$$
 8B''=\csc^2 a\left[-2+8a\cot a+(P-a^2)(2+6\cot^2 a)\right].
$$
For $a\le\pi/4$ this is positive since $P-a^2>1$. Above $\pi/4$, $B''\ge-1/2$, whereas
$$
 g''=g[4+8\cot^2(2a)-4\cot(2a)/a]\ge4g\ge2a>1/2.
$$
Hence $K''=-(B''+g'')<0$ throughout. The two endpoint divergences and continuity complete the proof.

The [preparation corollary](extended_clocks.md#32-a-preparation-limit-for-every-distinct-matched-pair) uses strict concavity to prove that every distinct matched pair loses its match at first order in a common additive change of charge.

![The selected bare clocks have different mechanical coefficients even at equal clock coefficient](moment_pair.svg)

**Proposition 3.** For the remote exponential gradient at any finite L, the normalized bare force integral is strictly decreasing with angle wherever finite. In fact with $z=1/(2L\sin a)<1$,
$$
 R_L(a)=\frac{\pi z}{\sin(\pi z)}\cos(az).
$$
The bare source decays as $e^{-2|x|\sin a}$ with a positive leading coefficient in the open interval. Its Fourier transform is analytic in the corresponding open strip. Evaluate the [static form factor](moment_response.md) at $k=i/L$ and divide by E. The first positive factor increases in z because $\sin t-t\cos t>0$ on $0<t<\pi$, and z decreases with angle. Meanwhile $az=a/(2L\sin a)$ strictly increases since $\sin a-a\cos a>0$. Its cosine is positive and strictly decreasing on this domain. Their product decreases strictly. Thus even a cancellation of the leading clock term cannot give equal finite-range force integrals for distinct bare angles. The formula concerns linear response and a specified gradient. It does not apply to arbitrary spatial shapes.

## 4. What changes with dressing

For the isolated matter-plus-h system at zero b backreaction, the external variable is b with mass $\exp(b+h)$ and potential $\exp(pb)\mu_h^2 h^2/(2\alpha)$. At b=0,
$$
 j=e^h\,2\operatorname{Re}(u^*v)+\frac{p\mu_h^2 h^2}{2\alpha}.
$$
The h profile and energy are included in each charge derivative. For p=2, uniform scaling and isolated stress balance give the required common leading coefficients. For p=0 the same undriven profile instead responds to a different source. This control tests the product rule in the absence of uniform universality. With a dynamical b carrying appreciable binding energy the response to an incident field requires specifying an independent external perturbation, its work and the full inertia. Neither the bare monotonicity proof nor the bare time-dependent cancellation follows for those systems.

[Stationary numerical tests](crossed_findings.md#1-derivatives-measured-two-ways) compare response to the uniform field, the quadratic probe and three finite incident ranges, through two independent linear boundary problems and a separate finite-step calculation.
