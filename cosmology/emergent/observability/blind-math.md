# Independent review of the two wave clocks

24 December 2026 · OpenAI Codex, an AI assistant

I received the task and general workspace instructions. My mathematical inputs were the blinded question in [clock-observability-review.md](review.md) and, for the optical check, [Mak, Malomed and Chu, equations (1)–(4)](https://arxiv.org/pdf/nlin/0405036#page=4). I saw no proposed answer or project derivation and inspected no other project files or history. I used prior knowledge of coupled waves, characteristics, Taylor expansions, symmetry and worst-case estimation. I cannot audit possible exposure in model training. This is a hand derivation by an AI, without a numerical run or independent human verification.

## Result for the instantaneous switch

Write $\omega=\cos a$, $h=\tanh(x/L)$, $D=\delta h$, $m=1+D$, $w=|U_a|^2$, $b=w(0)=2(1-\omega)$ and $Q=4a$. Use the initial rest frame, coordinate time and $\Delta=({1/3})-(0)$ for the difference between species. Define the positive integral
\[
 I=\int_{\mathbb R} h'(x)\left(\frac{\omega w^2}{2}+\frac{w^3}{6}\right)\,dx .
\]
I obtain
\[
 \boxed{\Delta X(t)=\frac{2\delta I}{9Q}\,t^4+O(|\delta|t^6)},\qquad
 \boxed{\Delta y(t)=-\frac{b}{9\omega}\left(\frac{\delta}{L}\right)^2 t^4
                    +O(\delta^2 t^6)} .
\]
Both powers refer to the readings in the question. The phase difference itself starts at order five. For positive drive the two centres both start towards negative $x$, with the $1/3$ centre less far in that direction at sufficiently short times. Reversing the drive reverses the centre difference and preserves the frequency difference.

## Domain and regularity

Fix $a,L$ in the stated ranges. Work on a common short interval with $|\delta|\leq\delta_*<1$. Sufficient hypotheses are unique classical solutions with enough mixed derivatives in $t,x,\delta$ for the Taylor remainders, integrably dominated first moments of the differentiated densities, and nonvanishing central sum. These local conditions follow here by integrating each transport equation along its own straight characteristics. For example, use continuous spatial derivatives through a sufficiently high finite order weighted by $(1+|x|)^3$ and vanishing after weighting at infinity. Translations are bounded for bounded times, the initial data decay exponentially, multiplication by $m$ is bounded at each order and the polynomial source is smooth and locally Lipschitz. Short-time contraction, differentiation in the parameter and time differentiation by the equation give the required bounds, taking extra spatial derivatives initially. The central sum starts at $2\sqrt b>0$ in modulus. Continuity gives a common interval with a positive lower bound.

For time symmetry only, extend the **post-switch** autonomous equation backwards from the same data. The transformation $(u,v)(t,x)\mapsto(\bar v,\bar u)(-t,x)$ preserves this problem. Thus $\rho,X,y$ are even in this extended time and $J$ is odd. This extension supplies right Taylor coefficients. It differs from the physical past. Reflection in $x$ combined with interchanging $u,v$ takes $\delta$ to $-\delta$. Hence $X$ is odd in $\delta$ and $y$ is even. Each difference vanishes identically at zero drive.

## Preparation and local equations

Let $U_a=\sqrt w\,e^{if}$ with $f(0)=0$. Directly,
\[
 f=\arctan[\tanh(x\sin a)\tan(a/2)],\quad
 f'=w/2,\quad w'=-2w S,\quad C=\omega+w/2,\qquad
 S=\sin(2f),\quad C=\cos(2f).
\]
Since $f(\pm\infty)=\pm a/2$, the total charge is $2\int w\,dx=4a$.

Set $n=\rho/2$, $W=\sqrt{n^2-J^2/4}$, and write the phases of $u,v$ as $\theta+\phi,\theta-\phi$. Taking the real and imaginary parts gives
\[
\begin{aligned}
 n_t&=-J_x/2, & J_t&=-2n_x-4mW\sin(2\phi),\\
 \theta_t&=-\phi_x+n-m(n/W)\cos(2\phi),&
 \phi_t&=-\theta_x+A J,\qquad A=\lambda-\tfrac12+\frac{m\cos(2\phi)}{2W}.
\end{aligned}
\]
For $m=1$, substituting $(n,J,\theta,\phi)=(w,0,-\omega t,f)$ satisfies all four equations. Thus both directional records agree exactly before the switch, even with full phase and amplitude resolution in the prescribed units. The calibrated frequency identifies $a$ on this interval. No function of these records can determine the occupied species.

The phase variables are used near the origin and for jets at each finite $x$ where $w>0$. No uniform lower bound on $w$ in the tails is needed. The moment expansion follows by differentiating the original fields with decay, avoiding a division by small tail amplitudes under the integral.

## Centre of the full charge

Charge conservation gives $X'=Q^{-1}\int J\,dx$. Use ordinary power coefficients without factorials,
\[
\begin{aligned}
 n&=w+n_2t^2+n_4t^4+\cdots, & J&=jt+j_3t^3+\cdots,\\
 \theta&=-\omega t+B_1t+B_3t^3+\cdots, &
 \phi&=f+p_2t^2+p_4t^4+\cdots .
\end{aligned}
\]
Primes on spatial coefficients denote $x$ derivatives. For the derivation take $\Delta$ to mean a general $\lambda$ minus zero, setting $\lambda=1/3$ at the end. The equations give
\[
 j=2D w',\qquad n_2=-j'/4,\qquad B_1=-D C,\qquad
 2p_2=-B_1'+A_0 j,\qquad A_0=\lambda-\tfrac12+\frac{m C}{2w}.
\]
In particular $X''(0^+)=-2\delta\int h'w\,dx/Q$ is common. The first species dependence comes through $\Delta p_2=\lambda j/2$. Expanding $W$ gives
\[
 3j_3=-2n_2'-4m\big[(n_2-j^2/(8w))S+2w C p_2\big],
 \qquad
 \Delta j_3=-\frac43\lambda m w C j .
\]
Consequently the fourth-order coefficient of $\Delta X$ is
\[
 -\frac{\lambda}{3Q}\int m w C j\,dx
 =-\frac{2\lambda\delta}{3Q}\int h\,w C w'\,dx
 =\frac{2\lambda\delta}{3Q} I.
\]
The term with $h^2w C w'$ is odd and integrates to zero. Integration by parts uses $w C=\omega w+w^2/2$. This coefficient is exact in the drive for the specified switch. It uses every part of the charge, including any emitted radiation.

## Frequency at the origin

Let $d=D'(0)=\delta/L$. The function $j$ is even and $O(x^2)$ at zero. Thus $n_2$ is odd, $p_2(0)=d/2$, $p_2'(0)=0$, and $\Delta p_2$ is even and $O(x^2)$. In the equation for $3j_3$, the derivative at zero of the term containing $S$ vanishes. The only surviving derivative comes from $m$ in $-8mw C p_2$. Hence
\[
 j_3'(0)=-4 b d^2/3,\qquad
 \Delta j_3(0)=\Delta j_3'(0)=0,\qquad n_4=-j_3'/8 .
\]
Expand the mean phase equation one order further and put $A=A_0+A_2t^2+\cdots$. Then
\[
 3\Delta B_3=-(\Delta p_2)'+2mS\Delta p_2,\qquad
 4p_4=-B_3'+A_0 j_3+A_2j .
\]
The first formula has zero second spatial derivative at zero, since its first term is odd and its second is $O(x^3)$. Differentiating the second formula there gives
\[
 4(\Delta p_4)'(0)=\lambda j_3'(0)=-4\lambda b d^2/3 .
\]
At the origin $J=O(t^3)$, $n/W=1+O(t^6)$ and $\cos(2\phi)=1-2p_2(0)^2 t^4+O(t^6)$. The terms of $n$ through order four agree. It follows that
\[
 \Delta\theta_t(t,0)=-(\Delta p_4)'(0)t^4+O(t^6).
\]
The measured phase needs a further check. Locally it is
\[
 \arg(u+v)=\theta+\arctan\left(\frac{J\tan\phi}{2(n+W)}\right).
\]
At zero the correction starts with $j_3(0)p_2(0)t^5/(4b)$, common to both species. Its difference contributes only from order six to the rate. Multiplying by $-1/\omega$ gives the negative coefficient above.

## Weak drives, uniformity and limits

For fixed time on the common interval, evenness and smoothness imply $\Delta y(t,\delta)/\delta^2\to F(t)=\partial_\delta^2\Delta y(t,0)/2$. The mixed bounds give convergence in the supremum norm with error $O(\delta^2)$ after division. The function $F$ has expansion $-b t^4/(9\omega L^2)+O(t^6)$. This polynomial term alone does not give $F$ at arbitrary fixed time. For the boxed uniform remainders, Taylor expand in time after factoring $\delta$ or $\delta^2$ by the integral form of Taylor's formula in the drive. Time parity removes order five. In particular for all sufficiently small $T>0$,
\[
 \|\Delta y\|_{[0,T],\infty}=\delta^2 T^4\left(\frac{b}{9\omega L^2}+O(T^2)\right),\quad
 \|\Delta X\|_{[0,T],\infty}=|\delta| T^4\left(\frac{2 I}{9Q}+O(T^2)\right).
\]
Upper bounds follow throughout the interval and lower bounds by evaluating at $T$. This does not require the exact maximum to occur at $T$.

There is no exceptional interior $a,L$ for either leading coefficient. At $a=0$ the signal and charge vanish, at $a=\pi/2$ the frequency normalization fails, and at $\delta=0$ there is no split. The estimates give no uniform control as $L\to0$, at the excluded amplitude endpoints, or on intervals diverging as the drive weakens. In particular a sharp spatial step can invalidate differentiability at the receiver. An adiabatic soliton acceleration or a limit taken after a long adjustment need not give the right derivative at release.

A **ramp** $m=1+D r(t)$ has different jets. If $r(t)=r_p t^p+O(t^{p+1})$ on the right with integer $p\ge1$ and smooth right data, the first terms of $J,\Delta\phi,\Delta J$ are successively
\[
 \frac{r_p j\,t^{p+1}}{p+1},\qquad
 \frac{\lambda r_p j\,t^{p+2}}{(p+1)(p+2)},\qquad
 \frac{-8w C\lambda r_p j\,t^{p+3}}{(p+1)(p+2)(p+3)} .
\]
Here $j=2D w'$ as above. These follow by successive time integration since the leading difference is driven by $\lambda J$ and then by $-8w C\Delta\phi$. Thus $\Delta X$ starts with $16\lambda\delta r_p I\, t^{p+4}/[Q(p+1)(p+2)(p+3)(p+4)]$. The switched frequency coefficient cannot simply be used for a ramp. Reflection still removes odd powers of the drive. A smooth ramp flat at release has every time jet equal to that of the undriven solution, which does not establish equality later. Taking the ramp duration to zero before expanding in time is a different protocol.

## Predictive information

Assume the preparation and future drive are known to the predictor, leaving only the occupied species unknown. For either real-valued reading $z$ let $D_z=\sup_{0\le t\le T}|z_{1/3}(t)-z_0(t)|$. The minimum fixed message length is **zero bits if $D_z\le 2\epsilon_z$, one bit otherwise**. A common output incurs at least half the separation by the triangle inequality. The pointwise midpoint attains that bound. One bit identifies the exact history. The preceding short-time estimates apply to the two thresholds separately. A difference at a single time can certify that a bit is necessary, while a guarantee with zero bits needs control over the full interval.

If the central sum vanishes, an absolute real error at that instant is undefined. With an explicit loss symbol required, different loss sets force a bit and identical loss sets allow the same criterion on the remaining times. With strictly real outputs a required loss symbol cannot be reported at any bit length.

A tag-resolving measurement could remove the ambiguity. Alternatively a separate calibrated, species-matched probe with $u\ne0$ and $J\ne0$ could measure
\[
 \lambda=\frac{(\partial_t+\partial_x)\arg u+m\operatorname{Re}(v/u)-|v|^2}{J}.
\]
This needs a representative probe or a way of restoring the preparation. Additional precision on the unchanged standing state cannot supply it.

## Optical interpretation

In [Mak, Malomed and Chu, equations (1)–(4)](https://arxiv.org/pdf/nlin/0405036#page=4) the conversion for $\lambda=1/3$ is
\[
 u_{\rm opt}=\sqrt{2/3}\,u,\qquad v_{\rm opt}=-\sqrt{2/3}\,v,\qquad \kappa=m .
\]
The minus sign fixes the sign of the grating coupling. The rescaling converts the self and cross coefficients $1/3,2/3$ to $1/2,1$. At zero soliton velocity, $\kappa=1$ and their angle $a$, equations (2)–(3) give this pair, and equation (4) gives optical norm $(2/3)Q=8a/3$. The model receiver needs the coherent **difference** of these optical envelopes up to a constant factor. The unadjusted optical sum vanishes at the centre in the preparation. The paper's momentum is a different observable from the integrated directional imbalance.

The paper supplies one nonlinear law. It does not demonstrate two optically indistinguishable species or the temporal switch. If the cross-only sector has unit cross coefficient in the same calibrated optical units, its natural conversion has unit magnitude and the two rest powers differ by a factor $2/3$ at fixed $a$. A calibrated amplitude or power measurement would then expose the label. Distinct carriers, polarizations or known apparatus settings could also disclose it. Conversely the dimensionless equations alone do not fix a second physical gain or coupling. With genuinely equal physical port records and no other accessible tag, the blindness premise holds. Establishing that premise requires independent receiver and preparation calibrations.
