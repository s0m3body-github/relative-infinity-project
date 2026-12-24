# Why the limiting label ratio exceeds two

*Analytical follow-up for independent review · [Receiver comparison and assumptions](dilation.md) · [Constant checks](curvature.py)*

For any **one** of the matched profiles in the interior of the certified velocity interval, keep the shape fixed while varying its signed offset $z$. Let $A(z)=1/\ln q_z$ be the one-sided coefficient from [Section 2](dilation.md#2-the-exact-coefficient-on-one-side), at the compatibility threshold $\eta=0.02$. We claim that $A$ is strictly convex for $-7<z<7$.

The original interval estimates permit a ratio below two because they bound the two costs separately. Convexity compares the **same profile** at three offsets. Under the uniform scattering and visibility hypotheses the displacement $s$ is positive and less than seven. Opposite signs of the speed mismatch are incompatible for the receiver launched from zero by [the two observation times](dilation.md#3-when-can-the-two-signs-share-labels). Hence

$$
\lim_{T\to\infty}\frac{N_0(T)}{N_s(T)}
=\frac{A(s)+A(-s)}{A(0)}>2 .
$$

This concerns preparation labels for continuous histories. Integer bit rounding and observations restricted to a finite schedule are separate questions.

## 1. The unique maximizing pair

Put $g(v)=-W'(v)>0$ for $v>0$ and $K(v)=g'(v)/g(v)$. The aperture formula gives

$$
f'(y)=\frac{\kappa\sin a}{\cosh(2\kappa y)+\cos a},
\qquad g(v)=\tfrac53[f'(v-12)-f'(v+12)].
$$

On subtracting the two fractions the numerator is a positive constant times $\sinh(2\kappa v)$. Thus, writing $J(y)=\sinh(2\kappa y)/(\cosh(2\kappa y)+\cos a)$,

$$
K(v)=2\kappa\,[\coth(2\kappa v)-J(v-12)-J(v+12)] .
$$

It decreases strictly since $\cos a>0$ makes $J$ increasing. In particular $G_z(v)=(v-z)g(v)$ on $v>\max(0,z)$ has strictly decreasing log derivative $1/(v-z)+K(v)$. The function $G_z$ vanishes at the left endpoint and decays at infinity, so it has a unique peak.

For fixed $q>1$, let $p=z+q(r-z)$. The derivative of $W(r)-W(p)$ with respect to $r$ is

$$
\frac{G_z(p)-G_z(r)}{r-z}.
$$

It is positive while both endpoints are on the increasing part of $G_z$, negative when both are on the decreasing part, and its numerator decreases strictly as they straddle the peak. The maximum is unique, with $r$ strictly before the peak and $p$ strictly after. At the threshold the two contact equations are

$$
W(r)-W(p)=\eta,\qquad (r-z)g(r)=(p-z)g(p).
$$

## 2. Curvature after optimizing the contact points

Use the first equation to define $p=p(r)$ locally, independently of $z$, with $p'=g(r)/g(p)$. Set

$$
x=r-z,\quad y=p-z,\quad q=y/x,\quad
\ell(r,z)=\ln(y/x).
$$

At contact $p'=q$ and $\ell_r=0$. Differentiating **before** imposing this stationarity gives

$$
\ell_{rr}=\frac{K(r)-qK(p)}{x},\quad
\ell_z=\frac1x-\frac1y,\quad
\ell_{rz}=-\frac{\ell_z}{x},\quad
\ell_{zz}=\frac1{x^2}-\frac1{y^2}.
$$

Indeed $p''=p'[K(r)-p'K(p)]$. The peak condition implies $xK(r)>-1>yK(p)$, so $\ell_{rr}>0$. The implicit function theorem applied to $\ell_r=0$ gives a smooth optimum, unique by Section 1. Along it the first derivative of the optimized length is $\ell_z$ and the second is $\ell_{zz}-\ell_{rz}^2/\ell_{rr}$. Differentiating its reciprocal yields

$$
A''(z)=\left(\frac{\ell_z}{\ell}\right)^2
\left[
\frac{2}{\ell}-\coth(\ell/2)+\frac{1}{x[K(r)-qK(p)]}
\right].
$$

The final positive term accounts for movement of the optimal contact points. Holding those points fixed would give the wrong sign.

## 3. Bounds throughout the offset interval

The [visibility enclosures](matched.md) imply $0.23<\kappa<0.26$. At 12 the function $G_z$ is increasing since $g'(12)>0$. At 16 its log derivative is negative. In fact for $v\ge11$, $\coth(2\kappa v)<1.01$, while $J(4)\ge\tanh(4\kappa)>0.5$ and $J(28)\ge\tanh(28\kappa)>0.99$. This gives $K(16)<-1/9$ and $16-z>9$. The peak is between 12 and 16.

Write $L=12-z>5$. The centred drop over length $B\le1$ from the [resolution check](band.py) is greater than $\eta$. Therefore

$$
q-1<\frac{1}{L-1/2},\qquad q<11/9 .
$$

Since $p>12$ we have $r>z+L/q>11$. Also $r<16$, whence

$$
x<L+4<23,\qquad y-x=x(q-1)<\frac{L+4}{L-1/2}\le2,\qquad y<25.
$$

The explicit formula gives $K(r)<2\kappa(2.01)$ and $K(p)>-2\kappa$, so $0<K(r)-qK(p)<2$.

For $u>0$ we have $\coth u<1/u+u/3$. Multiply through by $u\sinh u$ and differentiate the resulting difference to get $u(u\cosh u-\sinh u)/3>0$. Now $\ell<q-1<2/x$ and $\ell_z/\ell\ge1/y$. Consequently

$$
A''(z)>
\frac1{y^2}\left(\frac1{2x}-\frac{\ell}{6}\right) >\frac1{6\cdot23\cdot25^2}.
$$

Integrating twice supplies the explicit excess

$$
\frac{A(s)+A(-s)}{A(0)} >2+\frac{s^2}{6\cdot23\cdot25^2\cdot32},
$$

using $A(0)<32$. This deliberately conservative gap settles the sign under the stated assumptions. It gives little precision on the size of the excess.

The [rational check](curvature.py) reads the [disk bounds](data/dilation.json) after **dilation.py**. It checks the elementary numerical inequalities in Section 3. The contact equations, differentiability, passage to continuous histories and underlying scattering proof are analytical arguments for review.

## 4. Independent numerical checks

The [constant table and comparison](data/curvature.json) give an excess of at least $8281/6900000000$ using the fine displacement bound. Thus the analytical ratio exceeds **2.0000012**. The previously derived upper bound is **2.0922**.

As a check, the [second solver](curvature_probe.py) finds the two distances directly from the contact equations. It uses neither the original maximization over distance nor the outer search over dilation. On all 265 interior profiles, the resulting one-sided coefficients agreed with the original numerical values within $2.0\times10^{-11}$. Both methods use the same predicted shapes and shifts.

The [1,855 comparisons](data/contacts.json) use seven offsets per profile, including both signs of 6.9. The smallest sampled curvature was about 0.002796. Centred second differences at steps 0.08 and 0.04, combined as four times the finer estimate minus the coarser one, divided by three, differed from the analytical derivative by less than $1.6\times10^{-9}$. The smallest sampled label ratio was about 2.007018. These floating-point checks test the derivative and optimization. The strict lower bound follows from the inequalities above.

For reproduction use **python3 curvature.py** after the dilation check. The optional **python3 curvature_probe.py** uses SciPy and prints the contact records. The input forecasts and old dilation probes are held fixed.
