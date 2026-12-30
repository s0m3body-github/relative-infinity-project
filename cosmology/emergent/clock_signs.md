# Two strict signs without a computer

[Derivation of the temporal coefficient](clock_fourth.md) · [Independent interval bounds](clock_fourth.md#5-rational-certificate-for-both-inequalities) · [Force and two-tone tests](clock_fourth_checks.md)

**Claim.** For the bare positive-frequency massive Thirring family, $J/K$ and $(T-J)/K$ decrease strictly on $0<a<\pi/2$. Consequently **every** distinct ordered pair matched in $K$ obeys $0<\Delta J<\Delta T$. This proof starts from the real integral in [§2](clock_fourth.md). It requires neither special-function values nor a subdivision of the angle interval.

## 1. Quantities with no endpoint singularities

Write $s=\sin a$, $w=\cos a$ and put

$$
P=\pi^2/3-a^2,\quad N=wP+2as,\quad
p=a^4/24-\pi^2a^2/12+7\pi^4/360,\quad L=-p'=a(\pi^2-a^2)/6 .
$$

Here and below primes denote angle derivatives. Then $N'=s(2-P)$ and $L'=P/2$. Define $H=3wp+sL$, $G=F-4s^2H$ and $C_j=jwN+sN'$. From [§4](clock_fourth.md#4-a-one-angle-criterion-for-every-pair),

$$
 K=-\frac{N}{8s^2w},\qquad \frac{J}{K}=\frac{H}{2s^2N},
 \qquad \frac{T-J}{K}=\frac{G}{8s^4N}.
$$

Thus it suffices to prove $D_2=HC_2-sNH'>0$ and $D_4=GC_4-sNG'>0$. These numerators extend to the closed interval. We use $9<\pi^2<10$. In particular $P,N>0$, $0\le L<3$, and $p$ decreases to $p_* = 7\pi^4/5760$, where $1/12<p_*<1/8$.

Since $a\ge s$ and $a^2\ge 2(1-w)$, we have $P<4/3+2w$. Hence

$$
 C_4\ge C_2\ge 2w^2P+s^2(4w+2-P)>0 .
$$

## 2. The spatial numerator

Differentiation gives $H'=-2wL-s(3p-P/2)$. In particular,

$$
 D_2=3wpC_2+sLC_4+s^2N(3p-P/2).
$$

For $P\ge1$ the last parenthesis is positive. Indeed

$$
 3p-P/2=P^2/8+(\pi^2-3)P/6-\pi^4/90
 >1/8+1-10/9>0.
$$

At $s=0$ the first term is strictly positive. For $P<1$ we have $a>\sqrt{2}>\pi/3$, so $s>3/4$, $L\ge a\pi^2/8>a$ and $N<1+2a<3a$. Thus $sL>N/4$. Also $C_4\ge s^2(2-P)>s^2$ by the definition of $C_4$. Since $p\ge p_*>1/12$ by §1 and $P<1$, we have $3p-P/2>3/12-1/2=-1/4$. The second term alone exceeds $s^2N/4$, which covers the possible negative contribution of the last term. This proves $D_2>0$ including the other endpoint.

## 3. The temporal numerator

For $y\ge0$ write $t=e^{-y}$, $X=t(2w+t)$, $g(X)=(1+X)\log(1+X)-X$. The real integral derived from the forced equations is

$$
 F=12+52w^2+3w+2wN+\int_0^\infty W R\,dy,\qquad
 W=2s^2+2y+w^2 y^2+t(2w+4wy),\qquad R=t+g(X)/t .
$$

The inequalities $0\le g(X)\le X^2/2$ follow by integrating $0<g''(X)\le1$ twice from zero. Therefore

$$
 t\le R\le 11t/2,\qquad 0\le \partial_w R=2\log(1+X)\le6t .
$$

These bounds give an integrable majorant for the differentiated integrand, uniformly in angle. Because $W\ge0$, $R'=-s\,\partial_w R\le0$, and $W'=4sw-2swy^2-st(2+4y)\le4sw$, the integral contributes at most $22sw$ to $F'$. Using $N'\le 2s$ yields

$$
 F'\le -(104w+3)s+4ws-2sN+22sw
       =-s(78w+3+2N).
$$

The terms containing $L$ cancel in the derivative of $G$.

$$
 G'=F'+12s(s^2-2w^2)p-2s^3P .
$$

By convexity $\pi/2-a=\arcsin w\le\pi w/2<2w$ for $w>0$. Integrating $L<3$ back from the endpoint gives $p<1/8+6w$ throughout. Thus for $s>0$,

$$
 G'<-s(6w+3/2+2N)<0 .
$$

At $a=\pi/2$ the integral is positive and $H=L<3$, so $G>12-4L>0$. Monotonicity then gives $G>0$ everywhere. Since $C_4>0$ and $G'\le0$, this proves $D_4>0$.

## 4. Consequence for clocks

The two derivatives are $-D_2/(2s^3N^2)$ and $-D_4/(8s^5N^2)$. At two distinct angles in increasing order with the same $K<0$, multiplication by that common negative number reverses both strict inequalities. This gives $\Delta J>0$ and $\Delta(T-J)>0$.

With $A=\Delta T$, the limiting positive slope $\sqrt{\Delta J/A}$ is therefore real, strictly below one and simple in the reduced equation. The local branch still uses analyticity of the [constrained susceptibility](analytic_response.md). The argument does not assert that a finite drive, a preparation error or a second frequency preserves the cancellation. It gives the signs alone. The [64 rational cells](clock_bounds_results.json) supply quantitative lower bounds on the numerators.
