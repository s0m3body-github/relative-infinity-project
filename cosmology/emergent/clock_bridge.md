# Why the coefficients give a curve of equal readings

[Review guide](clock_review.md) · [Constrained inverse](analytic_response.md) · [Fourth coefficient](clock_fourth.md) · [Elementary signs](clock_signs.md)

This note fills in the steps between the forced equations and the existing matched-pair conclusion. It uses the even, decaying, fixed-charge response of a single bare clock, with a prescribed mass, a prescribed time coordinate and the centre phase as the readout. Nothing here tests the origin of time.

## From the ports to the readout

In the two Thirring equations take out the common factor $e^{-i\omega\tau}$ and call the remaining ports $W+iZ,W-iZ$. Write $W=A+\alpha+i\chi$, $Z=B+\beta+i\zeta$, $D=A^2+B^2$ and $M=A\zeta-B\chi$. To first order the intensities are $D+2(A\alpha+B\beta)\mp2M$. Adding and subtracting the equations gives the real amplitude rows of [§1](analytic_response.md#1-the-constrained-susceptibility) and

$$
\chi'=-\dot\beta-(1+\omega+D)\zeta+2AM,\qquad
\zeta'=\dot\alpha+(\omega-1+D)\chi+2BM .
$$

Prime denotes position and dot denotes laboratory time $\tau$. Differentiate in time **before** imposing harmonic forcing. Then $r=\dot\chi,t=\dot\zeta$ satisfy the last two rows with $u=\nu^2$ and zero multiplier. At the centre the sum has phase $-\omega\tau+\chi(0)/A(0)$ to first order. Its fractional frequency shift is $-r(0)/(\omega A(0))$. At zero frequency a constant rate can give a phase growing linearly in time. Recovering a periodic phase by dividing by $\nu$ would lose this case.

## The inverse and the static normalization

Fix $a$ strictly between zero and $\pi/2$ and $0<\eta<\sin a$. On each tail the [weighted contraction](analytic_response.md#2-bounded-inverse-at-zero) has one stable datum per block. The flux fixes the auxiliary multiplier, leaving the decaying phase mode $-(A,B)$. Translation is excluded by $\beta(0)=0$ since $B'(0)>0$. The charge derivative fixes the last coefficient since $Q_\omega/8=-1/(2\sin a)$. Differentiating the explicit solitary profile costs at most a factor $1+x$ in the exponential decay, so the charge tangent and its derivative belong to the same weighted space. This argument concerns the inverse at each fixed angle.

Here is a direct normalization check within that linear problem. Set $P=(A,B)$, $R P=(-B,A)$, $Y=P_\omega$, $X=(\alpha,\beta)$ and let $L$ be the two by two amplitude matrix at zero. With $(r,t)=-\lambda P$ and $F=\cos(kx)$,

$$
Y'=LY+RP,\qquad X'=LX+\lambda RP+(-B,-A)F .
$$

Because $\mathrm{tr}\,L=0$, the determinant satisfies

$$
\det(Y,X)'=-P\cdot X+\frac{\lambda}{2}\partial_\omega D
-\frac{F}{2}\partial_\omega(A^2-B^2).
$$

Both lower components vanish at the centre and both vectors decay. Integrate on the half-line and use the charge row. With $Q=4\int_0^\infty D\,dx=4a$ and $\rho_s=2(A^2-B^2)$ even, this gives

$$
\chi_a(0,v)=\frac{\lambda}{\omega}
=\frac{1}{4\omega}\partial_a\int_{\mathbb R}\rho_s(x)\cos(kx)\,dx,\qquad v=k^2 .
$$

Here $\chi_a$ denotes the susceptibility in squared variables. Hold physical $k$ fixed. The [stationary moment](moment_response.md) now gives $K=\partial_a I_2/(8\omega)$ directly.

## An explicit solution on the diagonal

Set $v=u$, $C=\cos(\nu x)$ and $H=\sin(\nu x)/\nu$ with $H=x$ at zero frequency. Then $C'=-uH$ and $H'=C$. The solution is

$$
\begin{aligned}
 \alpha&=AC/2+HA', &\beta&=BC/2+HB',\\
 r&=-\omega AC+uHB/2, &t&=-\omega BC-uHA/2 .
\end{aligned}
$$

Substitution uses only the two stationary equations and their derivatives. For example $2\alpha'=3A'C-uHA+2HA''$. The translation terms on the right give $2HA''$, the remaining terms give $3A'C-uHA$. Both odd entries vanish at zero. The charge integrand is $(DH)'/2$ with zero boundary values of $DH$. For complex $\nu$, $|H|\le x e^{|\nu|x}$ and $|C|\le e^{|\nu|x}$. The profile and its first two derivatives supply $e^{-x\sin a}$, leaving a strict exponential margin for $|\nu|<\sin a-\eta$. Both series are even in $\nu$. Thus this solution lies in the space of the inverse, including the origin, and $-r(0)/(\omega A(0))=1$.

## Division and the implicit function theorem

Intersect the [Neumann neighbourhoods](analytic_response.md#3-a-neighbourhood-without-poles) of the two clocks and shrink to a common polydisc. Write $\Delta$ for clock 2 minus clock 1. Analytic uniqueness gives $\Delta\chi(v,v)=0$. Integrating $\partial_u\Delta\chi$ along the segment from $(v,v)$ to $(u,v)$ gives a holomorphic quotient even on the diagonal. The axial expansions fix its coefficients,

$$
\Delta\chi(u,v)=(u-v)G(u,v),\qquad
G=\Delta K+\Delta T\,u-\Delta J\,v+O((|u|+|v|)^2).
$$

The expansion in the spatial direction has a minus sign because the divisor there is $-v$. For an exactly matched ordered pair, $\Delta K=0$ and [both strict signs](clock_signs.md) give $0<\Delta J<\Delta T$. Apply the implicit function theorem to **G**, whose $u$ derivative at zero is $\Delta T$. There is one local graph $u=g(v)$ of its zeros with $g(0)=0$ and $g'(0)=\Delta J/\Delta T$. Real data and uniqueness give a real graph. The positive square root of the analytic extension of $g(v)/v$ is analytic near zero and lies strictly between zero and one for sufficiently small real $v$. This is the second positive slope $\nu/k$ for $k>0$.

No uniform radius over pairs, nonlinear stability or persistence under imperfect matching follows. [Integer polynomial substitutions](../../repo/publication/diligence/papers/polynomial.py) check the four diagonal rows, flux, primitive, two modes and determinant. They cannot establish bounded invertibility or the inequalities.
