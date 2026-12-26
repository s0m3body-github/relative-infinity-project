# A second count and a monotonicity check with Arb

[Results and replay](README.md) · [Code](spectral.py) · [Ball enclosures](certificate.json) · [Original contour](../certificate.md)

The count concerns the direct scattering problem for the compact three packets. The calculation uses 160-bit Arb and Acb arithmetic via python-flint 0.9.0. It starts with the shape of the bumps. The integer contour samples and the previous speed enclosures are absent from its inputs. We retain the **analytic tail estimate** of Sections 1–2 of the original contour argument. Both methods therefore depend on the same reduction to a determinant and on that estimate. The inequalities below and the code require mathematical review.

## Transfer across a bump

Use $z=a+ih$, $\lambda=-e^{-iz/2}$ and $y=\cos\theta$. Write $g(x)=\exp[-1/(1-x^2/16)]$ on $|x|<4$ and zero elsewhere. The normalized zero-phase generator is

$$
A(x)=\begin{pmatrix}0&pg(x)\\pg(x)&d\end{pmatrix},
\quad d=-\sin z,\quad p=-iK\cos(z/2)
$$

with half that $p$ on either outer support. For each numerical node require $|p|+|d|<7$. Compute the transfer $Y$ from $-4$ to zero. Evenness and symmetry give $Y^{\mathsf T}Y$ on the whole bump. Transposition reverses the order of the factors. There is no complex conjugation. Two free gaps of length four and the phase conjugations give the affine determinant $F(z,y)=A_0(z)+yB_0(z)$ of [Section 1](../certificate.md). The real phase interval maps into $[-0.981,-0.831]$.

With $r=x+4$, $g\le e^{-2/r}$ on $0<r\le1/32$. Duhamel's formula bounds the norm error of free evolution through this edge by $|p|e^{-64}e^{7/32}/32$. For the half integral of $g^2$ the omitted piece is at most $e^{-64}/32$. Use $K^2=0.4/\int_{-4}^0 g^2$.

Divide each of the seven octaves $2^k\le r\le2^{k+1}$, $-5\le k\le1$, into six equal panels. On one panel let $x=x_0+\ell v$ with width $\ell$. On $|v|\le5$ we have $|x|\le |x_0|+5\ell<4$, so $\Re(1-x^2/16)^{-1}>0$ and $|g|\le1$. The panel fundamental matrix obeys

$$
Y_0=I,\qquad (n+1)Y_{n+1}=\ell\sum_{j=0}^n A_{n-j}Y_j
$$

in powers of $v$. Integration along a radial segment gives $\|Y\|\le e^{35\ell}$ on that disk. The coefficient estimate on radius five bounds each entry omitted after degree 50 at $v=1$ by $e^{35\ell}/(4\cdot5^{50})$. Integrating the Taylor series of $g^2$ costs at most $\ell/(4\cdot5^{50})$ per panel. The program inflates both real and imaginary parts before composing transfers. These errors are separate from rounding.

## Counting on the boundary

On $a=0$ use $u=\sinh h$. Then $d=-iu$ and $c=\cos(z/2)=\sqrt{(1+\sqrt{1+u^2})/2}$. The normalized evolution at real $u$ is unitary for a real phase. In the complex strip $|\Im u|\le0.18$ both square roots continue on the principal branch. Here $|1+u^2|\ge 1-0.18^2+(\Re u)^2$, $|c|\ge1/\sqrt2$ and $|c'|=|u/(4c\sqrt{1+u^2})|\le1$. Comparing with the real evolution on a disk of radius $R=0.18$ costs at most $32R$ in the integrated diagonal perturbation and $5.4R$ off diagonal, since the total absolute bump integral is below 5.4. Thus $|F|\le e^{38R}$.

Interpolate on 64 equal panels of $[0,4.5]$ at seven equally spaced nodes per panel with spacing $s=4.5/(6\cdot64)$. The complex divided difference of order seven on real arguments has norm bounded by $\sup|F^{(7)}|/7!$ by the simplex integral formula. Between consecutive node indices $j$ and $j+1$ the product of the seven distances is at most $s^7(j+1)!(6-j)!\le720s^7$. Cauchy's estimate makes the interpolation error at most $720e^{38R}(s/R)^7<0.004$.

On each of 48 closed subintervals per panel, enclose the two endpoint polynomials in $y$ with this error. A common strictly signed real or imaginary part puts the entire affine segment inside one open half-plane. Adjacent image enclosures share a true boundary value. Their inward normals therefore turn by at most one quarter-turn when lifted by the shorter arc. The argument stays within a quarter-turn of the assigned normal, so this lift gives the winding. The code checks seams and rejects opposite normals. Traverse the positive axis downwards, use conjugation on the negative axis and close through the right half-plane. This closure uses $\operatorname{asinh}(4.5)>2.2$ and the earlier analytic bound on both tails and $a=\pi$. The result is **two zeros counted with multiplicity** throughout the parameter interval.

## Continuing the upper root

Put $z=0.244+0.074i+0.04w$. On $|w|\le4$, $0.084\le a\le0.404$ and $|h|\le0.234$. The diagonal has nonpositive real part. For $y=\pm1$ the largest eigenvalue of the Hermitian part of the generator is at most $f(x)\sin(0.202)\sinh(0.117)$, where $f$ is the absolute bump profile including normalization. The integrated bound is below $\log 2$. Thus $|F(z,\pm1)|<2$, and the half-sum and half-difference bound $|A_0|,|B_0|$ by two.

Use 32 equispaced samples on $|w|=1$. The discrete Fourier coefficient of order $m$ includes terms $m+32j$ for $j\ge1$. Their sum in modulus is at most $2/(4^{32}-1)$ by the disk bound. Retain orders zero through 21. For $r=|w|/4<0.12$, the tails for each function and its $w$ derivative are bounded respectively by

$$
\frac{2r^{22}}{1-r},\qquad
\frac{r^{21}}2\left(\frac{22}{1-r}+\frac{r}{(1-r)^2}\right).
$$

For each of 128 closed parameter panels $J$, seven midpoint Newton steps give a trial centre $c$. Let $Y$ be a point approximation to the reciprocal derivative at that centre and the parameter midpoint. Let $X$ be the complex square of component radius 0.015 about zero. The test requires

$$
-YF(c,J)+(1-YF_w(c+X,J))X\subset\operatorname{int}X,
\qquad \sup|1-YF_w(c+X,J)|<1
$$

with the affine change of variable understood. For each fixed parameter this gives a unique simple zero in the box by contraction. The positive height and its conjugate exhaust the count, so successive panels follow the same root. The program repeats inclusion at the three reported phases with component radius $10^{-8}$.

Implicit differentiation gives $-dh/dy=0.04\Im(B_0/F_w)>0$ on every panel. Hence $db/d\theta=\operatorname{sech}^2(h)\sin\theta\,(-dh/dy)>0$ for the speed magnitude $b=\tanh h$ with $h>0$. In the original convention the right-moving pole is the **negative** height partner. The proof certifies the spectral variation. The step from poles to the charge recorded in a physical aperture still requires the separate asymptotic argument.
