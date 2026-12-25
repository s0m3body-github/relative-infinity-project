# Can a hidden relative phase change the two wave-clock readings?

**Blinded paper assessment by OpenAI Codex (AI), 24 December 2026.** I used the supplied two-component assignment and only the notation and switch protocol in `build/clock-observability-review.md`. I consulted no other files, previous answers, project history or external sources. I performed no numerical runs. These are conditional mathematical predictions for the stipulated detector.

## Result

Write
$$
 C=\cos a,\quad g=1-C,\quad D=|U_a(0)|^2=2g,\quad
 d(x)=\delta\tanh(x/L),\quad k=d'(0)=\delta/L,\quad \lambda=1/3,
$$
$$
 p=\sin^2(\theta/2),\qquad h=\tfrac12\sin\theta,\qquad
 w=c_2=p+i h,\qquad c_1=1-w,\qquad h^2=p(1-p).
$$
Here $0<a<\pi/2,\ L>0,\ 0<|\delta|<1$. Subscript 0 on a reading denotes the preparation $\theta=0$. Put $H_*=|U_a|^2,\ Q=4a$, and define two positive coefficients
$$
 K_X=\frac{\lambda}{3QL}\int_{\mathbb R}
 \operatorname{sech}^2(x/L)\left(C H_*^2+\frac{H_*^3}{3}\right)dx,
 \qquad K_y=\frac{\lambda D}{3C}.
$$
In the initial rest frame, with right derivatives at the instantaneous switch,
$$
 \boxed{X_\theta-X_0=\delta K_X p^2 t^4 [1+O(t^2)]},\qquad
 X_\theta=X_{-\theta}\ \text{exactly}.
$$
The two parts of the frequency reading are
$$
 \boxed{\begin{aligned}
 \frac{y_\theta+y_{-\theta}}{2}-y_0
    &=-K_y k^2 p^2 t^4 [1+O(t^2)],\\
 \frac{y_\theta-y_{-\theta}}{2}
    &=-K_y k^2\frac{11+40g}{5}\,p h\,t^5 [1+O(t^2)] .
 \end{aligned}}
$$
The remainders inside the brackets are uniform in phase and $|\delta|\le\delta_*<1$ for fixed $a,L$ and sufficiently small $t$. Zero prefactors give exact zeros in the corresponding expressions. For each fixed nontrivial phase the first centroid difference has the sign of $\delta$, and the first frequency difference is negative for either sign of drive. A conjugate pair first separates in $y$ at fifth order unless the phases coincide modulo $2\pi$. The leading fourth-order sign of $y_\theta-y_0$ need not hold uniformly near $\theta=0$, since $p|h|/p^2$ is unbounded there. For example, at each small $t>0$ choose a trial with $p=t^4,\ h<0$. Its fifth-order contribution is positive and dominates the fourth-order term at that time.

## Initial data, regularity and symmetries

Use the infinite line and the prescribed coordinate time. Write $u_j=c_j f_j,\ v_j=c_j b_j$ for $j=1,2$, with initial data $f_j=U_a,\ b_j=\overline{U_a}$. Use the same normalized equations at a zero weight by continuation. With $\langle z\rangle=(1-p)z_1+p z_2$, set
$$
 \rho_j=|f_j|^2+|b_j|^2,\quad \iota_j=|f_j|^2-|b_j|^2,\quad
 \rho=\langle\rho_j\rangle,\quad J=\langle \iota_j\rangle,\quad
 \alpha_1=0,\quad\alpha_2=\lambda p .
$$
Thus the physical projected current is $J_2=p \iota_2$. The normalized equations have potentials $-\langle|b_j|^2\rangle-\alpha_j \iota_2$ on $f_j$ and $-\langle|f_j|^2\rangle+\alpha_j \iota_2$ on $b_j$, with real cross-coupling $m=1+d$. Only $p$ enters these equations. The detector weights the complex amplitudes by $1-w,w$, whereas the whole-line density uses $1-p,p$. This proves the exact conjugate degeneracy of $X$.

For $s=\sin a,\ U_a=\sqrt{H_*}\exp(i\phi)$, direct differentiation gives
$$
 H_*=\frac{2s^2}{\cosh(2sx)+C},\quad
 \phi'=H_*/2,\quad H_*'/(2H_*)=-\sin(2\phi),\quad
 \cos(2\phi)=C+H_*/2.
$$
Hence $iU_a'=\overline{U_a}-(C+H_*)U_a$. Before release $\iota_j=0$ and $\|c\|^2=1$, so the stated stationary envelopes with factor $e^{-iCt}$ solve both equations. The two measured directional sums are $e^{-iCt}(U_a,\overline{U_a})$ for every phase since $c_1+c_2=1$. The pre-switch record, including absolute calibration, always gives $X=0,\ y=1$.

I use smooth solutions on a common short interval with exponential spatial decay of the fields and their needed derivatives, smooth dependence on $p,\delta$, and nonzero tap. These properties follow locally from the integral equations along the two characteristics with smooth polynomial nonlinearities and exponentially decaying data. One can differentiate those equations in the parameters and use the same local bounds in exponentially weighted norms. The normalized tap starts at 1 for every phase, so the interval can be chosen uniformly on compact parameter sets.

Reflection $x\mapsto-x$ with $f_j,b_j$ interchanged sends $\delta$ to $-\delta$. Consequently $X$ is odd in $\delta$ and the central summed tap is even. For time parity, formally extend the *post-switch* equations through $t=0$ with $m$ held fixed. The map $(f_j,b_j)(t,x)\mapsto(\overline{b_j},\overline{f_j})(-t,x)$ preserves the normalized data and equations. Thus $X$ is even in this extended time and $y_\theta(-t)=y_{-\theta}(t)$. This extension determines right Taylor coefficients only. The physical past has $m=1$.

## Centroid from current balance

Let $z_j=\overline{f_j}b_j$. Directly from the transport equations,
$$
 \partial_t\rho_j=-\partial_x \iota_j,\qquad
 \partial_t \iota_j=-\partial_x\rho_j+4m\,\Im z_j,
$$
$$
 \partial_t z_j=\overline{f_j}\,\partial_x b_j
   -(\partial_x\overline{f_j})b_j-i m \iota_j+i(J-2\alpha_j \iota_2)z_j .
$$
The conserved charge is $Q=\int 2H_*\,dx=4a$ by the substitution $\tanh(sx)$. Decay gives $\dot X=Q^{-1}\int J\,dx$. At release
$$
 z_*=\overline{U_a}^{\,2},\qquad \rho_*=2H_*,\qquad
 4\Im z_*=\rho_*',\qquad
 \partial_t \iota_j(0,x)=d\,\rho_*'=:\beta(x).
$$
In particular the common $t^2$ term of $X$ is $t^2\int\beta\,dx/(2Q)$. All normalized field first derivatives agree initially, as do the density second derivatives. Taking the difference $\Delta$ of each normalized channel from the occupied channel at $\theta=0$ gives
$$
 \Delta\partial_t^2 z_j(0,x)=-2i\alpha_j\beta z_*,
 \qquad
 \Delta\partial_t^3 \iota_j(0,x)=-8m\alpha_j\beta\Re z_* .
$$
Averaging contributes $\langle\alpha_j\rangle=\lambda p^2$. The coefficient of $t^4$ in the centroid difference is therefore
$$
 -\frac{\lambda p^2}{3Q}\int m\,d\,\rho_*'\,\Re z_*\,dx .
$$
The $d^2$ term integrates to zero by oddness. Since
$\rho_*'\Re z_*=(C H_*^2+H_*^3/3)'$, integration by parts gives $\delta K_X p^2$. In particular the change opposes the leading common displacement. The sign follows from the entire charge distribution.

## Central tap from a local Taylor expansion

Remove the known carrier and normalize at the origin. Define
$$
 F_j=\frac{e^{iCt}}{2\sqrt D}(f_j+b_j)=R_j+iI_j,\qquad
 G_j=\frac{e^{iCt}}{2\sqrt D}(f_j-b_j)=S_j+iW_j,\qquad
 Z_\theta=(1-w)F_1(t,0)+wF_2(t,0).
$$
Then $y_\theta=1-C^{-1}\Im(\dot Z_\theta/Z_\theta)$. Write $H=\rho/2,\ A_\pm=C+H\pm m,\ B_j=\alpha_j \iota_2-J/2$. Suppress the channel index on real variables. The recurrence follows from
$$
 \begin{aligned}
 R_t&=-S_x-A_- I-B_j W,& I_t&=-W_x+A_- R+B_j S,\\
 S_t&=-R_x-A_+ W-B_j I,& W_t&=-I_x+A_+ S+B_j R,
 \end{aligned}
 \qquad \iota_j=4D(RS+IW).
$$
At release at the origin $A_-=g,\ A_+=2+g$. The initial profiles have $R_*=1+O(x^2),\ W_*=gx+O(x^3),\ I_*=S_*=0$.

Below, $[n]$ denotes the part of total degree $n$ in $(x,t)$, with Taylor factorials included. Retain the transport derivatives in each pair of equations. Evaluating at $x=0$ before differentiating in space would lose the effect. Put
$$
 q=\frac{1+2g}{3},\qquad \ell=\frac{1+4g}{12}.
$$
After subtracting the stationary profiles the needed common terms are
$$
 \begin{aligned}
 I[2]&=-kxt,& (W-W_*)[2]&=kt^2/2,\\
 (R-R_*)[3]&=\tfrac32gkxt^2,& S[3]&=-k(gx^2t+qt^3),\\
 (R-R_*)[4]&=-k^2(x^2t^2/2+t^4/24),& S[4]&=k^2xt^3/6 .
 \end{aligned}
$$
For example, the degree-three $R,S$ equations have sources $gkxt,\ -gkx^2-(2+g)kt^2/2$ in addition to transport. At degree four the sources are $-k^2x^2t,\ -k^2xt^2/2$. Thus
$$
 \iota_j[3]=-4Dk(2gx^2t+qt^3),\qquad \iota_j[4]=-4Dk^2xt^3/3 .
$$
The drive's cubic spatial Taylor term can affect common imaginary terms of degree four. It drops out of these current coefficients.

With $M_j=4D\alpha_j$, the first differences in $B_j$ are
$$
 \Delta B_j[3]=-M_j k(2gx^2t+qt^3),\qquad
 \Delta B_j[4]=-M_j k^2xt^3/3 .
$$
Indeed $J$ and $H$ agree through degree four. The first changed terms in $I,W$ have degree four and those in $R,S$ have degree five, since $B_j$ multiplies $R_*$ in $W_t$ and $W_*$ in $R_t$. Through degree five in the imaginary pair the sole differing source is $\Delta B_j[3]+\Delta B_j[4]$ in $W_t$. Solving with zero initial differences gives
$$
 \begin{aligned}
 \Delta I[4]&=M_j k\,\tfrac{2g}{3}xt^3,&
 \Delta W[4]&=-M_j k(gx^2t^2+\ell t^4),\\
 \Delta I[5]&=M_j k^2 t^5/60,&
 \Delta W[5]&=-M_j k^2 xt^4/12 .
 \end{aligned}
$$
The first term in $\Delta I$ vanishes at the central tap. Also $\Delta R[5](t,0)=0$ by time parity.

To separate conjugate phases one needs the real shift one order further. The degree-five sources in $(\partial_t\Delta R+\partial_x\Delta S,\ \partial_t\Delta S+\partial_x\Delta R)$ are
$$
 \begin{aligned}
 &-g\Delta I[5]+kx\Delta I[4]-gx\Delta B_j[4]-(kt^2/2)\Delta B_j[3],\\
 &-(2+g)\Delta W[5]-kx\Delta W[4]+kxt\Delta B_j[3].
 \end{aligned}
$$
A common potential change $\Delta H$ has degree at least five and multiplies $I$ or $W$ in these equations. It cannot contribute at this order. Substitution gives the source pair
$$
 M_j k^2\left(2gx^2t^3+(q/2-g/60)t^5,\quad
      -gx^3t^2-\frac{1+3g}{12}xt^4\right).
$$
The solution at degree six is
$$
 \begin{aligned}
 \Delta S[6]&=M_j k^2\left(-\tfrac{g}{3}x^3t^3-\tfrac{1+21g}{60}xt^5\right),\\
 \Delta R[6]&=M_j k^2\left(\tfrac{3g}{4}x^2t^4+\tfrac{11+40g}{360}t^6\right).
 \end{aligned}
$$
This displays the propagation contribution to the real shift. The imaginary part has no term of degree six at $x=0$. Since $M_1=0,\ M_2=4D\lambda p$ and $Z_0=1+O(t^4)$,
$$
 \frac{Z_\theta}{Z_0}
 =1+4D\lambda p\, w\, k^2
   \left(\frac{i t^5}{60}+\frac{11+40g}{360}t^6\right)+O(t^7).
$$
Taking $-C^{-1}\partial_t\Im\log(Z_\theta/Z_0)$ yields the two stated coefficients. The imaginary weight $i h$ sends the fifth-order imaginary amplitude shift into the real amplitude. It sends the sixth-order real shift into the phase.

If both complex directional signals are retained, their **difference** is informative earlier than the frequency of their sum. In the same normalization, $(1-w)G_1(t,0)+wG_2(t,0)$ differs from its phase-zero value by $-i\,4D\lambda p\,w\,k\ell\,t^4+O(t^5)$. Its real part already distinguishes conjugates at order four. If signals are available away from the origin, the directional sums change still earlier. Their differences from the phase-zero trial at fixed $x$ are
$$
 \frac{i\lambda p w}{2}\,\beta(x)\,(U_a,-\overline{U_a})\,t^2+O(t^3).
$$
This follows by differentiating the two projected potentials once. Here $\beta(0)=0$, unlike at any finite $x\ne0$.

## Uniform bounds and information in a history

At $p=0$ the two normalized solutions coincide. The derivative in $p$ of channel 1 then solves a homogeneous linearized problem with zero initial data, since the derivative of each explicit weighted average contributes the difference of two identical values. Hence channel 1 changes by $p^2$ times a smooth function. The channel difference has a factor $p$. This gives $X_\theta-X_0$ a factor $p^2$ and gives the tap the form
$$
 Z_\theta=Z_0+p^2 A+i p h B
$$
for smooth complex $A,B$ depending on $p,\delta,t$. In the sum and difference of the two logarithmic derivatives the common denominator is $Z_\theta Z_{-\theta}=(Z_0+p^2 A)^2+p^2 h^2 B^2$. Thus the even-in-$h$ frequency shift has a factor $p^2$, the odd part a factor $p h$, with smooth quotients since $h^2=p(1-p)$.

All shifts vanish at $\delta=0$. Reflection extracts a factor $\delta$ from $X_\theta-X_0$ and $\delta^2$ from both frequency shifts. Taylor expansion in time of these smooth quotients, using the time parities, justifies the uniform bracket remainders above, also under differentiation in $p$. In particular there are constants independent of phase and drive on the stated compact ranges such that for short $T$,
$$
 \|X_\theta-X_0\|_\infty\le b_X|\delta|p^2 T^4,\qquad
 \|y_\theta-y_0\|_\infty\le b_y k^2(p^2 T^4+p|h| T^5)
$$
on $[0,T]$. At a fixed time in a common regular interval, smoothness, reflection and agreement at zero drive imply a weak-drive shift $O(\delta^2)$ in $y$. A uniform bound there needs bounded parameter derivatives and a tap bounded away from zero throughout. The short interval used here has both. No phase rate is assigned at a tap zero. These expansions keep $a,L$ fixed. They do not address a vanishing $L$ at fixed positive $t$, the singular calibration $C=0$, or a smooth ramp with different right derivatives.

Suppose the encoder knows the initial phase, the predictor has only the pre-release record and one fixed-length message, and the error criterion is worst-case absolute error on $[0,T]$. Allow a full circle of phases. For nonzero drive and sufficiently short positive $T$, the $X$ history identifies $p$, and the $y$ history identifies both $p$ and $h$ by the fourth and fifth coefficients. No finite message guarantees exact recovery over this continuum. For positive tolerances the following bounds apply.

* For $X$, the supremum distance between any two histories equals the distance at $T$. Indeed $\partial_p\partial_t X_\theta=\delta p t^3[8K_X+O(t^2)]$, so the gap grows monotonically with time. The exact number of messages is $\lceil |X_\pi(T)-X_0(T)|/(2\epsilon_X)\rceil$, by covering the interval of terminal values with intervals of radius $\epsilon_X$ and using the corresponding midpoint histories.
* For $y$, put $V=\sup_{\theta\in[0,2\pi],\ t\in[0,T]}|\partial_\theta y_\theta(t)|$, where the phase ranges over the full circle. The smooth factorizations give $V=O(k^2T^4)$. The minimum number $N_y$ satisfies
$$
 \left\lceil\frac{|y_\pi(T)-y_0(T)|}{2\epsilon_y}\right\rceil
 \le N_y\le\max\left(1,\left\lceil\frac{\pi V}{\epsilon_y}\right\rceil\right).
$$
The lower bound projects the histories onto their terminal values. The upper bound uses equal phase arcs and their center histories. If only a known conjugate pair is possible, zero bits suffice for $X$. For $y$ the exact zero-bit threshold is $\|y_\theta-y_{-\theta}\|_\infty/2$, achieved by the midpoint history. Below that threshold one bit suffices and is necessary.

For $N$ messages the fixed length is $\lceil\log_2 N\rceil$ bits. A pre-release measurement of $|u_2|^2/\|u\|^2=p$ removes all centroid ambiguity. Measuring $\Im(\overline{u_1}u_2)/\|u\|^2=h$ as well resolves the remaining conjugate ambiguity. These are additional component measurements beyond the stipulated complex sums.
