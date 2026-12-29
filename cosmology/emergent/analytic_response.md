# Local analyticity and arbitrary-order agreement of two extended clocks

Appendix to [How Extended Clocks Measure Spacetime](extended_clocks.md) · [Stationary response and coordinate map](moment_response.md) · [Phase convention](frequency.md)

## 1. The constrained susceptibility

Work on the line, with prescribed mass, unit background and a single centred stationary wave of angle $0<a<\pi/2$. Write $s=\sin a,\ \omega=\cos a$, and take the rotating ports to be $A+iB,A-iB$ with A even and B odd. They solve

$$
 A'=-(1+\omega+D)B,\qquad B'=(\omega-1+D)A,\qquad D=A^2+B^2.
$$

Both profiles and their first derivatives decay as $O(e^{-s x})$ on the positive half-line. For a driven even wave, use the amplitude variations $\alpha,\beta$ and **time derivatives** $r,t$ of the imaginary parts of the two rotating combinations in the [frequency calculation](frequency.md). This removes the constant phase freedom and avoids dividing by drive frequency. Put $u=\nu^2,\ v=k^2,\ F=\cos(kx)$. The augmented linear equations are

$$
\begin{aligned}
 \alpha'&=-2AB\alpha-(1+\omega+D+2B^2)\beta+t-BF,\\
 \beta'&=(\omega-1+D+2A^2)\alpha+2AB\beta-r-AF,\\
 r'&=u\beta-2ABr+(-1-\omega-D+2A^2)t,\\
 t'&=-u\alpha-(1-\omega-D+2B^2)r+2ABt+\ell A .
\end{aligned}
$$

Require $\beta(0)=t(0)=0$, decay and $\int_0^\infty(A\alpha+B\beta)\,dx=0$. The extra unknown $\ell$ allows arbitrary mathematical forcing in the last two equations. It vanishes for the physical drive. The measured susceptibility is $-r(0)/[\omega A(0)]$. At the centre the imaginary first-order perturbation of the port sum divided by its background amplitude is precisely the phase perturbation.

Fix $0<\eta<s$. Let $C^j_\eta$ have the sum of the sup norms of $e^{\eta x}f^{(i)}$, $0\le i\le j$. Work over the complex numbers. Let X be four copies of $C^1_\eta$ with the two centre conditions, plus one scalar, and Y be four copies of $C^0_\eta$ plus the scalar charge reading. Use sum norms. Write $L(u):X\to Y$ for left sides minus the homogeneous right sides, including the multiplier and the charge row. Its forcing is $(-BF,-AF,0,0,0)$.

## 2. Bounded inverse at zero

At $u=0$ the last block can be solved first. Both homogeneous two-by-two blocks have constant limits with eigenvalues $\pm s$ and exponentially decreasing matrix corrections. For clarity, write one block on a tail as $w'=Cw+N(x)w+f$, and let $P_\pm$ be the spectral projections of C. For $x\ge X_0$ prescribe a stable datum d and solve

$$
 w(x)=e^{-s(x-X_0)}d
 +\int_{X_0}^x e^{-s(x-y)}P_-(Nw+f)(y)\,dy
 -\int_x^\infty e^{s(x-y)}P_+(Nw+f)(y)\,dy .
$$

Choose $X_0$ so that

$$
 \left(\frac{\|P_-\|}{s-\eta}+\frac{\|P_+\|}{s+\eta}\right)
 \sup_{x\ge X_0}\|N(x)\|<1 .
$$

This is a contraction in the weighted uniform norm. The differential equation bounds the derivative in the same weight. Continuation over the finite interval to zero is bounded. All decaying solutions have this form by variation of constants, leaving one homogeneous coefficient per block.

For arbitrary added forcing $f_3,f_4$ in the phase block the exact flux identity is

$$
 (At-Br)'=-u(A\alpha+B\beta)+\ell A^2+Af_4-Bf_3 .
$$

At zero frequency choose $\ell=-\int(Af_4-Bf_3)/\int A^2$ on the half-line. The decaying solution then has $t(0)=0$ since $A(0)>0,\ B(0)=0$. Its remaining homogeneous freedom is a multiple of $(-A,-B)$. For the physical forcing the charge row in the flux identity gives $\ell=0$ also at nonzero frequency.

The decaying homogeneous amplitude mode is the translation $(A',B')$. It has $B'(0)=(1-\omega)A(0)>0$ by the solitary profile. Thus the condition $\beta(0)=0$ selects a unique solution at each value of the remaining phase coefficient. Increasing that coefficient by one adds $(\partial_\omega A,\partial_\omega B)$ to the amplitude solution, by differentiating the stationary equations. This variation has charge row

$$
 \int_0^\infty(A\partial_\omega A+B\partial_\omega B)\,dx
   =\tfrac18\,dQ/d\omega=-1/(2s),
 \qquad Q=4a .
$$

Hence the last free coefficient is uniquely determined for any specified charge row. All operations are bounded at fixed a and weight, proving bounded invertibility of $L(0)$. Localizing the clock and fixing the individual charge are essential steps in this argument.

## 3. A neighbourhood without poles

Write $L(u)=L(0)-uP$, where $P$ inserts $\beta,-\alpha$ into rows three and four. Set $N_a=\|L(0)^{-1}P\|_{X\to X}$. A sufficient neighbourhood is

$$
 |\nu|<\min\{1-\omega,N_a^{-1/2}\},\qquad |k|<s-\eta .
$$

For a pair take the intersection. The Neumann series converges there in operator norm. The forcing is holomorphic in v as a weighted function, by the cosine series and the exponential margin. Centre evaluation is bounded. The response is therefore analytic in $(u,v)$. The free tail sidebands have squared decay exponents $1-(\omega\pm\nu)^2$ for real frequency, so the first continuum threshold is $1-\omega$. The norm condition also protects against interior poles close to zero. This is a sufficient radius specified by an inverse norm. We have no numerical certification of its optimal value or of the absence of poles throughout the spectral gap. The proof concerns the evanescent forced response. It gives no relaxation or stability theorem for a freely launched wave.

## 4. The second curve and all its truncations

[Direct verification](clock_bridge.md) gives the solution on the diagonal, checks its charge and decay, and derives the static normalization from these same equations.

The transformed even solution for $k=\nu$ has unit response. Its first variation decays in space in the stated weights and has fixed charge. Uniqueness and analytic continuation give $\chi_a(u,u)=1$ locally. Divide the difference $\Delta\chi$ by $u-v$ using $\int_0^1\partial_u\Delta\chi(v+\theta(u-v),v)\,d\theta$. For exactly matched K the quotient vanishes at the origin and begins $Tu-Jv$, where $J=J_B-J_A$ and T is the temporal fourth coefficient. Assume $T\ne0,\ J/T>0,\ J/T\ne1$.

Write $z=k^2,\ q=\nu/k$. The power series after substituting $u=q^2z,\ v=z$ yields an analytic function

$$
 F(q,z)=\frac{\Delta\chi(q^2z,z)}{z^2(q^2-1)},\qquad
 F(q,0)=Tq^2-J .
$$

Here the arguments of $\Delta\chi$ are the squared variables. At $q_0=\sqrt{J/T}$ the derivative is $2Tq_0\ne0$. The analytic implicit function theorem supplies a locally unique positive branch $q(z)=\sum_{j\ge0}q_{2j}z^j$. If $q^{[n]}$ stops at $z^n$, Taylor expansion about the exact branch gives

$$
 \Delta\chi((q^{[n]})^2z,z)
 =-2Tq_0(q_0^2-1)q_{2n+2}\,k^{2n+6}+O(k^{2n+8}).
$$

Thus every truncation suppresses the linear difference through at least order $2n+6$. Equality of the leading order requires a nonzero first omitted coefficient. These statements require exact matching of the clock pair and the retained coefficients. The [measured signs and finite-precision limitations](extended_clocks.md#41-independent-precision-and-curvature-tests) are numerical evidence for the example. This proof supplies no general cancellation for a drive with a spread of slopes, a reciprocal scalar, arbitrary initial transients or nonlinear terms in drive amplitude.
