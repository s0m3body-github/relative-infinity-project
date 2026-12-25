# Energy and the oscillator record over a finite interval

25 December 2026 UTC · Independent AI-internal derivation by OpenAI Codex. I used the [local forecast](local-forecast.md) and the resting profile from the earlier blinded wave question. I did not consult results or run a computation. This is a conditional mathematical statement about the proposed one-dimensional dynamics.

**Main conclusion.** At fixed couplings and fixed finite observation time, a common weak displacement of amplitude $\alpha$ can first give a detector contrast at order $\alpha^3$ when the undriven matter responses agree. Below I prove a nonzero coefficient in continuous time just after arrival for the specified pulse. More generally, I obtain an upper bound $G C_T E_{\rm in}^{3/2}$ on the separation, uniform over common displacement shapes. In a bounded-error experiment with equal per-coordinate error $\epsilon>0$ and $G C_T>0$ this gives the necessary condition

$$
E_{\rm in}>\left(\frac{2\epsilon}{G C_T}\right)^{2/3}.
$$

Here $E_{\rm in}$ is the initial excess oscillator energy, $G$ is a bound on the readout gain and the finite constant $C_T$ is exhibited below. This condition cannot guarantee detection. It uses a common undriven matter response in the past of the observation. I give the weaker statement without that hypothesis as well.

## Equations and assumptions

At the two endpoints just one component is populated. Factor out its constant component phase and write the occupied pair as $z=(u,v)$. The coefficient is $\ell=0$ at $p=0$ and $\ell=\lambda=1/3$ at $p=1$. Write $\Delta$ for the latter minus the former, $D_\pm=\partial_t\pm\partial_x$ and $R=-2\operatorname{Im}(\bar u v)$. The canonical equations are

$$
\begin{aligned}
D_+u&=-iv+i[(1-\ell)|v|^2+\ell|u|^2]u+g f^2 v,\\
D_-v&=-iu+i[(1-\ell)|u|^2+\ell|v|^2]v-g f^2 u,\\
f_{tt}-f_{xx}+\Omega^2 f+kq&=-2gRf,\\
q_{tt}+\omega^2q&=-k f,\qquad s=q_t .
\end{aligned}
$$

The matter charge $\mathcal Q=\int(|u|^2+|v|^2)\,dx$ is conserved since its local flux is $|u|^2-|v|^2$. Pointwise $|R|\le |u|^2+|v|^2$. These bounds avoid any assumption that the entire Hamiltonian is positive.

Take $f=f_t=s=0$ initially, and the same $q(0,x)=Q(x)$ in both preparations. The exact increment in total initial Hamiltonian relative to the same matter state with $Q=0$ is

$$
E_{\rm in}=\frac{\omega^2}{2}\|Q\|_2^2 .
$$

Assume $\omega>0$, finite real couplings, finite charge, and unique regular solutions through a fixed $T$. Use the line or a periodic interval of length $P$. The sharp front calculation below uses the line or a cone unaffected by the seam. For Taylor expansions assume a regular solution branch through zero drive with bounded derivatives through order five in the drive on $[0,T]$. These finite-time derivatives also follow locally along bounded branches by the characteristic and wave integral equations. The sources are polynomial in the fields, and the time interval can be divided into finitely many short intervals for contraction and differentiation. No long-time orbital stability is assumed.

For the specified line data let $a=0.85$, $\nu_c=\cos a$, $W=\sin a\,\operatorname{sech}(x\sin a-ia/2)$ and $w=|W|^2$. Both undriven pairs have $z_*=e^{-i\nu_c t}(W,\bar W)$, with $J=0$ and $R_*=-w'$. For what follows it suffices that the two undriven $R$ fields agree in the past cone, even if the two underlying undriven matter solutions differ.

## Why the first possible detector contrast is cubic

Set $Q=\alpha\psi$ with $\psi$ fixed. The sign reversal $(f,f_t,q,s)\mapsto-(f,f_t,q,s)$ leaves $z$ unchanged. On the regular branch,

$$
\begin{aligned}
z_\ell&=z_*+\alpha^2 z_{2,\ell}+O_T(\alpha^4),&
R_\ell&=R_*+\alpha^2 R_{2,\ell}+O_T(\alpha^4),\\
(f,q,s)_\ell&=\alpha(f_1,q_1,s_1)+\alpha^3(f_3,q_3,s_3)_\ell+O_T(|\alpha|^5).
\end{aligned}
$$

These are ordinary power coefficients. They need no short-time approximation. Define
$$
\mathcal L_*(F,Q')=
\big(F_{tt}-F_{xx}+(\Omega^2+2gR_*)F+kQ',\ Q'_{tt}+\omega^2Q'+kF\big).
$$
The first-order pair solves $\mathcal L_*(f_1,q_1)=0$ with initial displacement $\psi$ in $q_1$ alone. The field already feels the resting matter at this order, identically in both preparations.

Write $N_\ell(z)$ for the first two right sides at $f=0$. With zero perturbation data the next equations are

$$
\begin{aligned}
(D_+u_{2,\ell},D_-v_{2,\ell})&=D_{\mathbb R}N_\ell(z_*)z_{2,\ell}+g f_1^2(v_*,-u_*),\\
R_{2,\ell}&=-2\operatorname{Im}(\bar u_{2,\ell}v_*+\bar u_*v_{2,\ell}),\\
\mathcal L_*(\Delta f_3,\Delta q_3)&=(-2g f_1\Delta R_2,0),\qquad \Delta s_3=\partial_t\Delta q_3 .
\end{aligned}
$$

The derivative is real linear, including conjugate variations. The term proportional to $\ell\,\delta J$ survives even though $J_*=0$. Matter can change at order $\alpha^2$. Its reaction on the field requires a further factor of $f$. Smooth centroid and nonvanishing continuous-phase diagnostics can therefore differ at order $\alpha^2$ even when the oscillator difference is only $O_T(|\alpha|^3)$. A phase zero or an ambiguous unwrap invalidates that phase expansion.

For any fixed collection of bounded linear observations of $(q,s)$, let $\sigma_\psi$ be the sup norm of their contrasts applied to $(\Delta q_3,\Delta s_3)$. The separation is $|\alpha|^3\sigma_\psi+O_T(|\alpha|^5)$. If $\sigma_\psi>0$, the small-error infimum of detectable input energy along this fixed shape is

$$
\frac{\omega^2\|\psi\|_2^2}{2}
\left(\frac{2\epsilon}{\sigma_\psi}\right)^{2/3}
[1+O_T(\epsilon^{2/3})].
$$

This is a local threshold for exact dynamics and the bounded-error convention below. It asserts no monotonicity at large drive. A zero cubic coefficient needs separate analysis.

## Does the specified detector have a nonzero cubic term?

There is an analytical check just behind the front. It concerns a continuous trace and does not certify any of the registered samples or their margins.

Let $b=-1/2$ be the right edge of the displacement, $x_D=1$, $d=x_D-b=3/2$, and $r=b+t-x$ the lag behind the right front. Write $\psi(b-y)=A_e y^8+O(y^{10})$ on the inside, with $A_e=3(\pi/2)^8$ and $K=k A_e/(2\cdot9\cdot10)>0$. The one-dimensional wave integral gives, for $t\ge r>0$,

$$
f_1(t,b+t-r)=-K r^{10}+O_T(r^{11}).
$$

Indeed the freely oscillating source contributes $-k/2$ times the integral of $\cos(\omega s)\int_0^{r-s}\psi(b-y)\,dy$ from $s=0$ to $r$. Terms proportional to $f_1$ and the induced part of $q_1$ gain at least one further power because the illuminated width of each backward cone slice is at most $r$. Iterating the integral bound first gives $f_1=O_T(r^{10})$, also for $t<r$. The exceptional initial interval $0<t<r$ has length at most $r$ along a right characteristic.

The matter equations then give $v_{2,\ell}=O_T(r^{21})$ and $u_{2,\ell}=r^{20}\zeta_\ell(t)+O_T(r^{21})$. Both variations are initially $O_T(r^{20})$ by characteristic integration and Gronwall. The left characteristic stays illuminated for at most $r/2$, giving the extra power for $v_{2,\ell}$. On the right characteristic the leading coefficient uses the smooth background at $x=b+t$. The initial interval just described only contributes to the remainder.

Evaluate all following background quantities on that front. Let $C-iS=v_*/u_*$, so $C=\nu_c+w/2>0$, $S=\sin(2\arg W)$ and $(\sqrt w)'=-S\sqrt w$ along the front. For $\xi_\ell=\zeta_\ell/u_*$ the right characteristic equation becomes

$$
\dot\xi_\ell=(S+iC)\xi_\ell+2i\ell w\operatorname{Re}\xi_\ell+gK^2(C-iS),\qquad \xi_\ell(0)=0.
$$

Put $H=gK^2\sqrt{w(b)}$, $U_\ell=\sqrt w\operatorname{Re}\xi_\ell/H$ and $V_\ell=(gK^2\sqrt w-\sqrt w\operatorname{Im}\xi_\ell)/H$. Then

$$
\dot U_\ell=C V_\ell,\qquad
\dot V_\ell=-(C+2\ell w)U_\ell,\qquad (U_\ell,V_\ell)(0)=(0,1).
$$

In the time variable $\theta=\int_0^t C\,ds$ the equation for $U_\ell$ is $U_\ell''+(1+2\ell w/C)U_\ell=0$. Its squared frequency is at most $7/3$ since $w/C<2$. Thus $U_\lambda$ remains positive for $0<\theta\le\theta(d)\le d<\pi/\sqrt{7/3}$ by comparison with the constant upper frequency. Equivalently, on the interval preceding a putative first zero, the constant-frequency sine propagator adds a nonnegative correction to the positive free sine. Comparison with $U_0=\sin\theta$ in the other direction gives

$$
U_\lambda(\theta)-U_0(\theta)
=-\int_0^\theta\sin(\theta-y)\frac{2\lambda w(y)}{C(y)}U_\lambda(y)\,dy<0
$$

through arrival, where the coefficients on the right are evaluated at the inverse time.

Write $\Delta R_2(t,b+t-r)=r^{20}B(t)+O_T(r^{21})$. Substituting $\xi_\ell$ into $R_{2,\ell}$ gives $B(t)=-2H\,\partial_t(\sqrt w\,\Delta U)$. The same identity follows from $D_+|u|^2=-R+2g f^2\operatorname{Re}(\bar u v)$. Consequently

$$
I_d=\int_0^d B(t)\,dt=-2H\sqrt{w(x_D)}\,\Delta U(d)>0 .
$$

The wave source for the difference is now $2gK B(t)r^{30}$ to leading order. Integration over the illuminated strip supplies the factor $r^{31}/31$ and the wave kernel supplies $1/2$. The last time slice of thickness $O(r)$ and the induced field terms only affect the next order. Finally the oscillator integrates once for velocity and twice for displacement. At $t=d+r$, $x=x_D$,

$$
\begin{aligned}
\Delta f_3 &= gK I_d\,r^{31}/31+O(r^{32}),\\
\Delta s_3 &=-k gK I_d\,r^{32}/(31\cdot32)+O(r^{33}),\\
\Delta q_3 &=-k gK I_d\,r^{33}/(31\cdot32\cdot33)+O(r^{34}).
\end{aligned}
$$

Thus any continuous point record from time zero to a fixed $T>d$ contains a nonzero cubic coefficient. For a sufficiently small fixed positive lag and then sufficiently small positive amplitude the velocity difference is negative. The very high lag power matters. Neither the sign at a later peak nor success at a discrete sample follows by extrapolation. For $T\le d$ the detector remains exactly quiet. This argument uses the order-eight edge of this particular pulse.

## A bound uniform over displacement shapes

The preceding Taylor expansion alone would leave open a sequence of increasingly narrow or specially shaped inputs. The following conservative estimate closes that gap for the stated one-dimensional system. All constants are analytical upper bounds. They can be extremely loose at large $T$.

Let $\mathcal A$ contain the oscillator locations read during $[0,T]$. Work in their backward cone $\mathcal D=\{(t,x):0\le t\le T,\ \mathrm{dist}(x,\mathcal A)\le T-t\}$. Every characteristic or wave cone used below stays in $\mathcal D$. Let $m$ be the $L^2$ norm of the initial displacement in its base, counting a periodic point only once. Then $\omega^2m^2/2\le E_{\rm in}$. Set $N=1$ on the line and $N=1+\lfloor 2T/P\rfloor$ on a ring to bound the number of copies in an unrolled cone slice. Use the larger charge if the two charges differ. Define

$$
\Phi_c(t)=\int_0^t e^{cs}\,ds,\quad
\beta=\Omega^2 T+k^2T^2/\omega+|g|N\mathcal Q,\quad
A_T=\frac{|k|\sqrt{2TN}}{2}\Phi_\beta(T).
$$

**Step 1. Control the field by input energy.** The exact oscillator solution is
$$
q(t,x)=Q(x)\cos\omega t-k\int_0^t\frac{\sin\omega(t-s)}{\omega}f(s,x)\,ds .
$$
Let $F(t)$ be the running supremum of $|f|$ in $\mathcal D$ for either solution. A wave cone slice has width at most $2T$, integral of $|Q|$ at most $\sqrt{2TN}\,m$, and integral of $|R|$ at most $N\mathcal Q$. Insert the oscillator solution into the wave integral with kernel $1/2$. This gives
$$
F(t)\le \tfrac12|k|\sqrt{2TN}\,m\,t+\beta\int_0^t F(s)\,ds,\qquad
F(T)\le A_T m.
$$
Only the induced part of $q$ needs a supremum bound. The common free point value cancels from the difference. Thus a large peak at fixed $L^2$ norm does not invalidate this estimate.

**Step 2. Bound the matter reaction.** Let $B_*$ bound the modulus of each undriven component on $\mathcal D$, choose any $B>B_*$, and set
$$
L_B=1+3B^2,\qquad U_T=|g|B A_T^2\Phi_{L_B}(T),
\qquad m_0^2=\frac{B-B_*}{2U_T}.
$$
Assume $T>0$ and $kg\ne0$, since zero time or either missing coupling gives zero contrast. In the maximum component norm, $N_\ell$ is Lipschitz with constant $L_B$ inside that ball. Each cubic is a convex combination of products of three bounded factors for these two $\ell$. Characteristic integration up to any first exit gives $\|z_\ell-z_{\ell,*}\|_\infty\le U_T m^2$. For $m\le m_0$ this precludes exit by continuity. Since $|R(z)-R(z_*)|\le4B\|z-z_*\|_{\max}$, a common undriven $R_*$ implies
$$
\|\Delta R\|_\infty\le8B U_T m^2\qquad(m\le m_0).
$$
For $m>m_0$, use instead the charge bound $\int_I|\Delta R|\le 2N\mathcal Q$ on any cone slice $I$. Combining both ranges,
$$
\int_I|\Delta R|\le H_T m^2,\qquad
H_T=\max\{16TB U_T,\ 2N\mathcal Q/m_0^2\}.
$$
The second term allows the bound to cover any larger common input for which both solutions remain regular.

**Step 3. Propagate the difference to the oscillator.** In the wave equation write $\Delta(R f)=R_\lambda\Delta f+f_{\ell=0}\Delta R$. The first term contributes to the same $\beta$ as before. The second gives a forcing bounded after spatial integration by $|g|A_T H_T m^3$ including the wave kernel. The difference has zero initial data. Therefore
$$
\|\Delta f\|_{\infty,\mathcal D}\le |g|A_T H_T\Phi_\beta(T)m^3.
$$
Define the oscillator response bound
$$
J_\omega(T)=\max\left\{\int_0^T|\cos\omega t|\,dt,\
 \int_0^T\frac{|\sin\omega t|}{\omega}\,dt\right\}.
$$
The same oscillator solution and its time derivative give
$$
\sup_{x\in\mathcal A,\,0\le t\le T}\max(|\Delta q|,|\Delta s|)
\le C_T E_{\rm in}^{3/2},\qquad
\boxed{C_T=\left(\frac{\sqrt 2}{\omega}\right)^3
 |k|J_\omega(T)|g|A_T H_T\Phi_\beta(T)}.
$$
All constants refer to the dimensionless units of the model. There is no optimization over $B$ in this display. The proof uses finite charge, finite propagation and the one-dimensional wave kernel. A claim for a point receiver in higher dimensions would need a separate estimate.

## Aperture, measurement rule and failure cases

A point coordinate, any subset of the samples, or a normalized average over a finite spatial or temporal aperture has gain at most one in the maximum norm. More generally, suppose each reported scalar is Lipschitz in the available $(q,s)$ histories with constant at most $G$. For linear space-time weights this is bounded by the sum of their absolute masses on both channels. Then the reported separation is at most $G C_T E_{\rm in}^{3/2}$. If every coordinate may suffer an arbitrary absolute error $\epsilon$, the two error sets intersect exactly when every difference is at most $2\epsilon$ — their midpoint is an allowed common reading. Guaranteed discrimination therefore requires the strict energy inequality at the start. Use separate error-normalized coordinates if the two tolerances differ. An unbounded derivative, arbitrary amplifier or division by a vanishing signal has no such supplied gain bound.

**Background mismatch.** A decaying line profile copied onto a ring need not be an exact smooth periodic resting solution. For the forecast interval the backward cone of $x_D=1$ through time 6 is contained in $[-5,7]$, well away from the seam on the stated domains. Finite propagation is a property of the continuum equations. It does not certify a truncated Fourier computation. For arbitrarily late finite times on the ring check the undriven solutions themselves. With
$$
r_*=\sup_{s,I}\int_I |R_{\lambda,*}(s,x)-R_{0,*}(s,x)|\,dx
$$
over the relevant cone slices, the same proof gives a raw coordinate bound
$$
|k|J_\omega(T)|g|A_T\Phi_\beta(T)\,m\,(r_*+H_T m^2).
$$
A true mismatch can create a linear contrast. Even without any common-background hypothesis, Step 1 alone bounds the coordinates of the difference by $2|k|J_\omega(T)A_T m$. That supplies a weaker necessary energy scale proportional to $\epsilon^2$ at fixed gain. A common quiet oscillator at exactly zero drive is insufficient to infer cubic response.

**Counterexamples and limits.**

- If the observation cone misses the source, both records agree at every energy. If the reaction $-2gRf$ is deleted, the real subsystem is independent of the preparation. Setting $\lambda=0$ at the two endpoints also erases this contrast. No lower bound is an existence theorem for a usable detector.
- The two signs of the hidden component phase at fixed $p$ are related by constant component phase rotations acting on each matched pair $u_j,v_j$. They give the same $R$, charge and oscillator histories for all common inputs. Their coherent summed matter phase need not agree.
- Different actuator waveforms for the two preparations can send an ordinary direct signal at first order. Access to the matter phase, a separately powered probe, adaptive input or stored initial detector information changes the experiment. The energy here excludes preparing the matter, copying, amplification and permanent memory.
- With perfect real precision and the continuous point record after arrival, the nonzero cubic term permits arbitrarily small positive input. Repeated trials with specified stochastic noise need a probability-of-error calculation. The worst-case box criterion cannot supply that calculation. There is no time-independent lower bound from constants that depend on $T$.
- The prescribed-drive limit changes the law. If $Q$ is multiplied by $b_0$ and $g$ replaced by $g/b_0^2$, the rescaled field $f/b_0$ drives matter at the original strength while its reaction coefficient is $2g/b_0^2$. On a regular branch through the one-way limit the rescaled detector contrast is $O_T(b_0^{-2})$, and the physical unscaled contrast is $O_T(b_0^{-1})$ in model units despite input energy growing as $b_0^2$. This is a separate limit from weak input at fixed couplings.

The conditional cost arises from the specified interaction, the available record and its finite error. The analysis gives no universal energy per bit or empirical distinction from ordinary Hamiltonian evolution.
