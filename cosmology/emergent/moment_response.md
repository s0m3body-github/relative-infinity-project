# How Extended Matter Measures Spacetime

## Clock response, scalar inertia and the limits of universality

Research note for the one-dimensional model · [Frozen predictions](moment_forecast.md) · [Earlier centre detector and boundary repair](frequency.md) · [Scalar inertia](scalar_speed.md)

### A source moment fixes the spatial coefficient

Unit matter speed, nonlinearity and unperturbed mass are used throughout this section. Take a bare solitary wave at rest, \(0<a<\pi/2\), with \(Q=4a,\ E=4\sin a,\ \omega=\cos a\). Its scalar source is
\[
 \rho_s=2\operatorname{Re}(u^*v)=
 \partial_x^2\ln[\cosh(2x\sin a)+\cos a].
\]
The two asymptotic slopes give \(S=4\sin a\). Subtract \(2|x|\sin a-\ln2\) inside the logarithmic expression before integrating twice by parts. Its second derivative is supported at zero and contributes nothing to \(I_2\). On the positive half-line the remainder is twice the real part of \(\ln(1+\exp(ia-2x\sin a))\). Integrating the series is justified by summability of the integrated absolute terms. Thus
\[
 I_2=\frac{4}{\sin a}\sum_{j\ge1}\frac{(-1)^{j+1}\cos(ja)}{j^2}
 =\frac{\pi^2/3-a^2}{\sin a}.
\]
The last equality follows from the cosine series of \(a^2\) on \([-\pi,\pi]\).

For a centred even external mass perturbation, stationarity at fixed charge gives the first energy variation \(\int\rho_s\,\delta m\,dx\). Differentiating with respect to Q gives the change of frequency. At unit mass the static susceptibility of the centre phase for a cosine of wavenumber k therefore begins at
\[
 \chi_a(0,k)=1-K(a)k^2+O(k^4),\qquad
 K=\frac{\partial_Q I_2}{2\omega}=
 -\frac{a}{4\sin a\cos a}-\frac{\pi^2/3-a^2}{8\sin^2a}.
\]
The full static form factor supplies a stronger test. With \(z=k/(2\sin a)\),
\[
 \int \rho_s(x)\cos(kx)\,dx
   =2\pi k\,\frac{\cosh(az)}{\sinh(\pi z)} .
\]
Indeed, in the scaled variable \(y=2x\sin a\), differentiating the transform of \(\partial_y^2\ln(\cosh y+\cos a)\) with respect to a at fixed z gives \(2\pi z^2\sinh(az)/\sinh(\pi z)\). To see this, integrate \(e^{izy}\sin a/(\cosh y+\cos a)\) on a rectangle of height \(2\pi i\) through the two intervening simple poles \(i(\pi\pm a)\). The value at \(a=0\) in the scaled coordinate is \(2\pi z/\sinh(\pi z)\) from the double pole of \((1+\cosh y)^{-1}\). The Q derivative of the final formula holds physical k fixed, including the a dependence of z.

### The temporal coefficient from a symmetry

Let \(p=t+x,\ q=t-x\), \(U'=e^{F(p)},V'=e^{G(q)}\). For a prescribed positive mass \(m=\sqrt{U'V'}\), take
\[
 T=(U+V)/2,\quad X=(U-V)/2,\quad
 u=\sqrt{V'}\,u_0(T,X),\qquad v=\sqrt{U'}\,v_0(T,X).
\]
In the first equation \(2i\partial_p u\), the reversal term and the cubic term all acquire the same factor \(U'\sqrt{V'}\). The second equation acquires \(V'\sqrt{U'}\). This proves the transformation locally whenever \((\partial_t^2-\partial_x^2)\ln m=0\). It applies to prescribed mass. The self-field equation would need its own transformation.

For \(F=G=A\cos(\nu\,\cdot)\) and equal primitives vanishing at zero, \(\ln m=A\cos(\nu t)\cos(\nu x)\). At \(x=0\), \(X=0\), \(dT/dt=e^{A\cos(\nu t)}\) and both spinor factors are equal and real. Hence
\[
 -\frac{1}{\omega_i}\partial_t\arg(u_i+v_i)(t,0)=e^{A\cos(\nu t)}
\]
for each transformed wave. At release \(T=0\), \(X(x)=\int_0^x e^{A\cos(\nu y)}dy\), and the amplitude factor is \(\sqrt{dX/dx}\), preserving the integrated charge on the line. An untransformed initial state can contain a free transient. On a periodic ring the transformed circumference must also be used. Truncating a line profile at a seam approximates this experiment.

### Why the coefficients have opposite signs

Take the bounded reflection-symmetric harmonic particular solution at fixed charge with no added free mode. The centre tap measures the negative phase derivative divided by its own carrier frequency. In the [linearized variables](frequency.md) the phase derivative removes the constant phase freedom. Near zero, the equations for this tap are even in frequency and the spatial forcing is even in k. Here is a justification of local regularity on the bare isolated branch.

Use the half-line with exponentially weighted decaying profiles, weight \(e^{\epsilon x}\) for \(0<\epsilon<\sin a\). The first-order equations have limiting exponents \(\pm\sin a\) in each of the amplitude and phase blocks at zero frequency. Each block has a one-dimensional decaying homogeneous space. This follows by variation of constants on a sufficiently distant tail, where the exponentially small coefficient remainder makes the stable and unstable integral equations a contraction. Continue to the origin by the linear ODE. At zero frequency the phase block is independent of the amplitude. Its decaying solution is proportional to the stationary pair \((A,B)\). The odd boundary condition on its second component holds. In the inhomogeneous problem add a scalar multiple of A to the last equation. The flux identity for \(At-Br\) fixes this multiplier uniquely since \(\int A^2 dx>0\). The decaying homogeneous amplitude solution is the translation \((A',B')\), excluded by \(\beta(0)=0\) since \(B'(0)\ne0\). The remaining free phase-block coefficient varies the frequency along the branch. Its charge derivative is \(dQ/d\omega=-4/\sin a\ne0\). The fixed-charge constraint therefore fixes it. These steps yield a bounded inverse for the augmented system at zero. For the physical forcing the auxiliary multiplier vanishes by the integrated flux identity and zero charge variation.

The perturbation of that operator is bounded and linear in \(\nu^2\). Its local inverse is analytic by the convergent inverse series. The forcing \((B,A)\cos(kx)\) is analytic in \(k^2\) in the weighted space for sufficiently small complex k. This argument concerns the gapped, centred, forced linear problem. It gives no decay theorem for the initial-value problem.

The transformed solution has unit susceptibility along \(k=\nu\). Expanding the unique linear solution at the origin therefore forces
\[
 \chi_a(\nu,k)-1=(\nu^2-k^2)\big[K(a)+O(\nu^2+k^2)\big].
\]
Analyticity gives the local factor by subtracting the value on the diagonal in \((\nu^2,k^2)\). The signed B-minus-A law follows. If K is exactly matched, the quadratic term cancels. The temporal fourth-order coefficient is a further dynamical quantity. Rounding the second angle can leave a small quadratic term.

### A free scalar and a prescribed mass

There are three separate tests of motion. The weak impulse divided by the inertia of a translating profile, the acceleration of an energy centre with a specified interaction convention and a trajectory inferred from signal exchanges have distinct measurement protocols. The [first two](record_findings.md) already give different answers. None is automatically determined by the clock coefficient.

In the bare test with a gapless imposed wave, \(\nu^2=c_s^2k^2\), unequal K implies a nonzero response for sufficiently small nonzero k when \(c_s\ne1\). This excludes equality for all compositions and these waves at the mechanical speed \(1/\sqrt2\) under those assumptions. In the actual free scalar equation, \(\nu^2=\Omega^2+c_s^2 k^2\). Holding the stationary functional fixed gives \(\Omega=(\pi/192)c_s/(1/2)\). At the special speed the diagonal occurs at \(k=\sqrt2\,\Omega\). A low-frequency substitution about the joint origin is not an asymptotic proof along a fixed gapped dispersion curve as \(k\to0\).

Compare a standing incident scalar mode with no backreaction to a linear scattering solution in which the perturbation sourced by the clocks travels outward. For a finite nonzero incident k the outgoing Green function uses \(\gamma=-ik\). The equilibrium source is periodic and localized as in the earlier outgoing test. The perturbing field is the incident \(\cos(kx)\) plus the outgoing field induced by both matter profiles. The response is per unit incident mass amplitude. The finite-load background is not unity, so this is not exactly a prescribed unit log-mass modulation on the dressed object. Keep both quadratures and check changes with domain and order. The exact null transformation applies only to the bare prescribed multiplication. A counterexample at a tested coupling does not exclude other laws of matter.
