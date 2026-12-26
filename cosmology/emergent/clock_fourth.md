# The temporal fourth coefficient of a massive Thirring clock

[Constrained equations](analytic_response.md) · [Stationary response](clock_mechanics.md) · [Tests and signed readings](clock_fourth_checks.md) · [Study ledger](runs.md#fourth-order-clock-response)

**Result.** On the bare positive-frequency branch, take the even, decaying, fixed-charge response of the central phase rate to a prescribed log mass. Use the same unit-mass background, centre and carrier normalization throughout. Write
$$
 \chi_a(\nu,0)=1+K(a)\nu^2+T(a)\nu^4+O(\nu^6),\qquad
 \chi_a(0,k)=1-K(a)k^2+J(a)k^4+O(k^6).
$$
Here $T$ denotes a **single** clock. The pair coefficient in the [original experiment](extended_forecast.md) is $A=T(a_2)-T(a_1)$. The [earlier appendix](analytic_response.md#4-the-second-curve-and-all-its-truncations) writes $T,J$ for what we call $A,\Delta J$ here. We derive a finite expression for $T$ using polylogarithms of orders at most four. The [elementary proof](clock_signs.md) establishes both signs on the whole branch. Section 5 gives independent quantitative bounds.

**Theorem.** For every $0<a_1<a_2<\pi/2$ with $K(a_1)=K(a_2)$,
$$
             0<J(a_2)-J(a_1)<T(a_2)-T(a_1).
$$
Thus every distinct matched pair has a second local branch of zeros with positive limiting slope strictly below one. This statement concerns the linear susceptibility. The frequency interval of existence can depend on the pair. Neither the slope nor the interval is universal.

## 1. Remove the unknown fourth-order profile

[Kaup and Lakoba](https://doi.org/10.1063/1.531392) give the squared eigenfunctions, adjoint pairings and closure for the massive Thirring scattering problem. An alternative here is to project the **zero-frequency** equations onto the charge tangent. This avoids any assumption about normalizing continuum modes in the forced problem.

Write $s=\sin a,\ w=\cos a$. Denote the two real stationary components of the [analytic appendix](analytic_response.md#1-the-constrained-susceptibility) by the column $P=(A_0,B_0)^t=\sqrt D(\cos\phi,\sin\phi)^t$. Let $L$ rotate by $+\pi/2$. The profile gives
$$
 D=\frac{2s^2}{\cosh(2sx)+w},\quad
 C=\cos(2\phi)=w+D/2,\quad S=\sin(2\phi)=\frac{s\sinh(2sx)}{\cosh(2sx)+w},
 \quad D'=-2SD,\quad 2\phi'=D,\quad S'=CD .
$$
Primes through §2 mean spatial derivatives. Expand the amplitude and phase-rate columns as $fP+gLP$ and $cP+dLP$. For spatially uniform forcing and $u=\nu^2$, substitution into the four rows gives
$$
\begin{aligned}
 f'&=-2Cg+d-S, & g'&=2Sg+2Df-c-C,\\
 c'&=(D-2w)d+ug, & (Dd)'&=-uDf .
\end{aligned}
$$
The two odd components vanish at zero, $\int_0^\infty Df\,dx=0$, and $\chi=-c(0)/w$. The physical multiplier vanishes by the integrated flux equation. Subscripts $j$ denote coefficients of $u^j$, with no factorials. Only $j=0$ carries the explicit forcing. The [bounded inverse](analytic_response.md#2-bounded-inverse-at-zero) justifies the series and decay. In particular each relative component times $\sqrt D$ decays exponentially, even though relative components themselves can grow.

At order zero differentiate the uniform scaling $\sqrt m\,P(mx)$ with frequency $mw$. Then integrate the two phase rows at the next order, fixing the constant by the known quadratic coefficient.
$$
 f_0=\tfrac12-xS,\quad g_0=xD/2,\quad c_0=-w,\quad d_0=0,
 \qquad d_1=-x/2,\quad c_1=w(x^2/2-K).
$$

Write $\partial_w P=U P+V LP$ on the unforced family. Differentiating gives $U'=-2CV,\ V'=2SV+2DU+1$. In particular
$$
 V=-\frac{S+xwD}{2s^2},\qquad
 H_0(x)=\int_x^\infty DU\,dx'=-\frac{1}{2s}-V
       =\frac{Dh}{2s^2},\qquad
 h=wx-\frac{w+t}{2s},\quad t=e^{-2sx}.
$$
Indeed $V=\partial_w\phi$, with $\tan\phi=\tan(a/2)\tanh(sx)$, and $\int_x^\infty D=a-2\phi(x)$. The determinant identity
$$
 [D(Ug_2-Vf_2)]'=-D(f_2+Uc_2+Vd_2)
$$
has zero boundary terms. The charge row removes $f_2$. Integrate $DUc_2=-H_0'c_2$ by parts and substitute $c_2'$. Since $H_0(0)=-1/(2s)$, this yields
$$
 T=-\frac{c_2(0)}w=-\frac{1}{sw}\int_0^\infty
      \{Dh g_1-(s+2wh)D d_2\}\,dx .
$$
The central observable thus depends only on the first dynamical amplitude correction and its integrated charge.

## 2. A convergent real integral

Eliminate $f_1$ from the amplitude rows. Using $D''/D=4S^2-2CD$ gives
$$
 (Dg_1'-D'g_1)'=(Dc_1)'-2xS'.
$$
Integrate from infinity. The primitive of $2(S-s)$ vanishing there is $\ell=\log(1+2wt+t^2)$. Hence
$$
 g_1'+2Sg_1=c_1+\frac{2x(s-S)+\ell}{D}.
$$
Put $W=g_1+Dd_2,\ Z=g_1-W=-Dd_2$. Then $W(0)=Z(0)=0$, and
$$
 W'=g_1'-Df_1=\frac{x(w+t)}{2s}+\frac{\ell}{2D},\qquad
 Z'+2SZ=c_1+W'-2SW .
$$
The integrand of the last formula for $T$ becomes $(s+2Ch)Z+DhW$. Two elementary multipliers suffice,
$$
 b=\tfrac12+wx(w+t)/s,\qquad
 v=sx+w^2x^2+(w/s)(x+1/(2s))t .
$$
Check $b'-2Sb=-s-2Ch$ and $Dh-2Sb=-v'$ directly. Up to any finite $X$ the integral is therefore
$$
 \int_0^X [bc_1+(b+v)W']\,dx-[bZ+vW]_0^X.
$$
There is a boundary subtraction here. Dropping $vW$ would give a divergent integral. In fact $Z$ decays exponentially and $W'=wx/(2s)+w/(4s^2)+O((1+x)t)$. Hence $W$ is a quadratic polynomial plus an exponentially small remainder. The polynomial part of $v$ has zero constant term. Consequently the boundary term at $X$ has **no constant term** in its polynomial part. The integral on the left before integration by parts converges. All growing powers of $X$ must cancel, leaving precisely the integral of the decaying part of $bc_1+(b+v)W'$.

Set $y=2sx,\ t=e^{-y}$, and define
$$
 P_0=2s^2+2y+w^2y^2,\quad P_1=2w+4wy,\quad
 R=(t^{-1}+2w+t)\ell-2w .
$$
The decaying part, after multiplication by $32s^4$, is
$$
 2w^2yt(y^2-8s^2K)+P_0(2yt+R)+P_1t[2y(w+t)+R+2w].
$$
Since $R=O(t)$, every term is integrable. With $N=w(\pi^2/3-a^2)+2as$ and $K=-N/(8s^2w)$, integrating just the elementary terms gives
$$
 \boxed{T=-\frac{F}{64s^6w}},\qquad
 F=12+52w^2+3w+2wN+\int_0^\infty(P_0+tP_1)R\,dy .
$$
In particular the sign of a single $T$ is negative. For $X=t(2w+t)$ one has $R=t+[(1+X)\log(1+X)-X]/t>0$. Inferring the sign of a difference takes a further step.

## 3. Closed form

Let $z=-e^{ia}$, $L_r=\operatorname{Li}_r(z)$ on the principal branch, and $L_r^{[h]}=L_r-\sum_{m=1}^{\max(h,0)}z^m/m^r$. For $j=0,1,2$, put $p=j+1$ and define
$$
 M_{jh}=-2j!\operatorname{Re}
 \begin{cases}
 L_{p+1},& h=0,\\
 \displaystyle \frac{L_1-\mathbf1_{h=-1}z}{h^p}
   -z^{-h}\sum_{r=1}^p\frac{L_r^{[h]}}{h^{p+1-r}},
      &h=-1,1,2.
 \end{cases}
$$
If $P_{ij}$ is the coefficient of $y^j$ in $P_i$ from §2, then
$$
 \boxed{F=12+40w^2+3w+2wN+
 \sum_{i=0}^1\sum_{j=0}^{2-i}P_{ij}
    (M_{j,i-1}+2w M_{j,i}+M_{j,i+1})}.
$$
This and $T=-F/(64s^6w)$ give $A$ by subtraction. No extrapolation or inverse of a differential operator remains.

To see the formula, integrate $y^j(t^h\ell-2w\mathbf1_{h=-1})$ for $M_{jh}$. The $h=-1$ subtraction removes precisely the first log-series term. Expanding $\ell=-2\operatorname{Re}\sum_{n\ge1}z^nt^n/n$ gives the sum of $z^n/[n(n+h)^p]$ over $n\ge1,\ n+h>0$, times $-2j!$ and a real part. Absolute integrated summability justifies this step. Partial fractions give the displayed expression, taking common partial sums before passing to the limit for order one. For the $tP_1$ term the constant subtraction in $R$ contributes $-2w\int tP_1\,dy=-12w^2$. This explains the two different $w^2$ terms in §§2 and 3.

## 4. A one-angle criterion for every pair

Primes now denote angle derivatives. Write
$$
 p_4=a^4/24-\pi^2a^2/12+7\pi^4/360,\quad
 H=3wp_4-sp_4',\quad G=F-4s^2H .
$$
The static transform gives $J=-H/(16s^4w)$. Instead of locating a second root for every angle, consider
$$
 \frac J K=\frac{H}{2s^2 N},\qquad \frac{T-J}K=\frac{G}{8s^4N}.
$$
The denominators are positive inside the interval. These ratios decrease strictly if
$$
 D_2=H(2wN+sN')-sNH'>0,\qquad
 D_4=G(4wN+sN')-sNG'>0 .
$$
These expressions extend continuously to both endpoints. The [direct inequalities](clock_signs.md) prove both signs on the entire closed interval. Section 5 checks them with two interval methods. At any two distinct ordered angles with equal $K<0$, multiplying the two strict decreases by this **same negative value** gives $\Delta J>0$ and $\Delta(T-J)>0$. This proves the theorem without taking differences of nearly coincident roots. At the maximum of $K$ there is no distinct partner.

For the [analytic susceptibility](analytic_response.md#4-the-second-curve-and-all-its-truncations) the reduced equation at zero wavenumber is now $Ar^2-\Delta J=0$. Its positive root $r_0$ lies in $(0,1)$ and is simple. The implicit function theorem supplies the local branch. The null direction at $r=1$ follows separately from conformal covariance. The proof places no lower bound on an omitted higher-order coefficient and gives no finite-amplitude protection for the second branch.

## 5. Rational certificate for both inequalities

[Replay both certificates and check the two tones](clock_fourth_checks.md#check-the-proof-and-both-numerical-certificates) · [Higher-precision audit](clock_sign_results.json)

The [verifier](clock_bounds.py) uses integers and rational numbers only. The [returned cells](clock_bounds_results.json) have lower bounds, rounded **down** to thousandths, of at least
$$
              D_2\ge 1.652,\qquad D_4\ge 49.393 .
$$
The bounds apply to the derivative numerators. The optimal constants may be larger. Here is the full enclosure procedure.

* Divide $2a/\pi$ into 64 closed equal cells. Bound $\pi=16\arctan(1/5)-4\arctan(1/239)$ by the 12- and 13-term alternating sums. Use 11 and 12 terms of the sine and cosine series at the lower end of each angle endpoint enclosure, enlarged by its width using the unit derivative bound. The alternating tails decrease there. Monotonicity supplies the hull across a cell. Round selected endpoints outwards to multiples of $10^{-14}$.
* For $X=t(2w+t)\in[0,3]$, let $g(X)=(1+X)\log(1+X)-X$. Replace $g''=1/(1+X)$ by
$$
 \frac25\sum_{n=0}^{23}\left(\frac{3-2X}{5}\right)^n .
$$
  The error is at most $\delta=(3/5)^{24}$ by the exact geometric remainder. Integrate the polynomial twice with zero initial data to get $\sum_{m=2}^{25}c_m X^m$. Since $X\le3t$, the error in $R=t+g(X)/t$ is at most $9t\delta/2$, and in $\partial_w R=2g'(X)$ it is at most $6t\delta$. Both true functions increase with $w$. Use their respective endpoint enclosures on each cell.
* For $\int_0^\infty y^jt^h R\,dy$ use the polynomial
$$
 \frac{j!}{(h+1)^{j+1}}+
 \sum_{m=2}^{25}c_m\sum_{k=0}^m
 \binom mk(2w)^k\frac{j!}{(2m-1-k+h)^{j+1}},\quad h=0,1 .
$$
  Its $w$ derivative gives the second polynomial. The two error bounds integrate to $9\delta/2$ and $6\delta$ times $j!/(h+1)^{j+1}$ respectively. This controls the full infinite tail. Multiply the derivative by $-s$ for the angle derivative and also differentiate $P_0,P_1$.
* Insert the intervals in §2 and §4 using all four endpoint products for multiplication. Use $N'=s(2-\pi^2/3+a^2)$, $H'=2wp_4'-s(3p_4+p_4'')$ and $G'=F'-8swH-4s^2H'$. Require both rounded lower bounds strictly positive on every cell. The [tests](test_clock_bounds.py) include a deliberately insufficient one-cell, one-term attempt. It must remain undecided.

The [other verification](clock_fourth.py) uses the polylogarithms directly with 88-bit Arb arithmetic. In §3 the angle derivative of $M_{jh}$ is $-2j!\operatorname{Re}(i z^{-h}L_p^{[h]})$. Evaluate each polylogarithm at the midpoint and enlarge each component by twice the angular radius. Indeed the derivative of $L_r$ is $i L_{r-1}$, with $L_0=z/(1-z)$. On this arc the bounds follow from $|1-z|\ge\sqrt2$, $L_1=-\log(1-z)$ and $\sum n^{-2}<2$. The [first cover](clock_fourth_results.json) used 20 intervals, splitting four of the original 16. The rational certificate does not depend on these special-function evaluations.

The two verifiers share the analytic reduction in §§1–2. The [original four-row solver and complex sidebands](clock_fourth_checks.md) test that reduction by independent numerical routes. Neither empirical agreement nor the finite cell bounds say anything about the nonlinear lifetime of an initially perturbed soliton.
