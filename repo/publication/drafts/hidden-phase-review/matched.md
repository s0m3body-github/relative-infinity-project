# Can the moving receiver miss its own pulse?

*Mathematical argument for independent review · [Integer and rational checks](visibility.py) · [Returned bounds](data/matched.json) · [Complex phase](complex.md)*

**Claim under the [spectral certificate](../certificate.md), [speed enclosures](speed.md) and [uniform aperture argument](uniform.md).** For every preparation in the closed interval, a radius-12 receiver starting at the origin and moving at its **exact** outgoing speed has limiting reading at least **36.9898%** of the total charge 2.4. This covers phase 14. Even when the observer commits to a single such speed and can query only that trajectory, predicting all preparations to one percentage point costs

$$
B(T)=\log_2\log T+O(1).
$$

There is no quantitative onset estimate. The limit need not hold on a line with a fixed speed rounding error. The argument below bounds the displacement without fitting a trajectory or enclosing oscillatory real-axis quadrature.

## 1. The central packet bounds the norming constant

Work in the original spatial system at time zero with the free exponentials included. Write $w=e^{h+ia}=\lambda^{-2}$ for the right pole, $b=\tanh h$, $\kappa=\cosh h\sin a$, and $\tau=e^{i\theta}$. Let $O,C$ be the unnormalized zero-phase outer and central transfers. They are symmetric by reversal of each even packet and have determinant one by tracelessness. With $G$ the diagonal gap transfer, put

$$
O_\theta=\begin{pmatrix}l&m/\tau\\m\tau&n\end{pmatrix},
\quad GCG=\begin{pmatrix}X&Y\\Y&Z\end{pmatrix},
\quad M=O_\theta(GCG)O_\theta .
$$

Since $\det G=1$, $Y=C_{12}$. At a zero, $M_{11}=0$ and $M_{21}=\gamma$ in the original Jost convention. The free factors of the incoming first column at $-16$ and the outgoing second column at $16$ agree. Thus $M_{12}=-1/\gamma$. Subtracting the two off-diagonals after rotation cancels $X,Z$ and uses $ln-m^2=1$,

$$
\boxed{P=\frac{\gamma}{\tau}+\frac{\tau}{\gamma}
      =-2i\sin\theta\ Y.}
$$

For $g>1$, if $|\gamma|$ or its reciprocal is at least $g$, the point $P$ lies on or outside the ellipse with semiaxes $g+1/g,g-1/g$. This follows by writing $\gamma/\tau=r e^{i\varphi}$. A rectangle enclosing $P$ strictly inside that ellipse bounds **both** possible moduli without selecting a square-root branch.

## 2. Bounding radiation using the conserved charge

Use the scalar factor of [Part III, Section 4](uniform.md#4-weak-limits-and-the-exterior-diagonal-jump). Write $A=1+\xi|r(\xi)|^2$ and $\xi_0=\sqrt{(1+\nu)/(1-\nu)}$ for ray $\nu$. Then

$$
L(\nu)=\frac{1}{2\pi}\int_{|\xi|>\xi_0}\frac{\log A(\xi)}{\xi}\ d\xi,
\qquad \Delta_\nu(0)=e^{-iL(\nu)}.
$$

The integrand is nonnegative on both axes because $A>0$ and $A-1$ has the sign of $\xi$ when nonzero. Hence $L$ decreases continuously to zero as $\nu$ increases to one.

Here we need the tail phasor argument on each fixed ray $0\le\nu<1$. Sections 4–8 of Part III work on each compact interval $[0,\nu_1]$ with $\nu_1<1$. The stationary points stay bounded and separated from zero. Even at ray zero the left factor decays exponentially since $b$ is bounded below. No estimate at the light cone is required.

Reflection interchanges the fields, so the charge to the right of any $x\ge0$ is in $[0,1.2]$ and is exactly 1.2 at zero. The pole contributes a half-charge phase in $[0,2a]$. By the tail phasor formula, taking a subsequential limit on any fixed ray places $L(\nu)$ in

$$
\bigcup_{k\in\mathbb Z}\left(2\pi k+[-2a,0.6]\right).
$$

Continuity from $\nu=1$ selects the interval containing zero. At ray zero the pole contributes its full half-charge $2a$, so $L(0)=0.6-2a$. In particular $0\le L(b)\le0.6-2a$.

The real part of the logarithm of $\Delta_b(w)$ weights the nonnegative measure above by $\xi\ \mathrm{Im}(w)/|\xi-w|^2$. Its minimum and maximum on the line occur at $- |w|$ and $|w|$. Therefore

$$
-\tfrac12 L(b)\tan(a/2)\le\log|\Delta_b(w)|
\le\tfrac12 L(b)\cot(a/2).
$$

## 3. From an ellipse to a detector reading

Let $F$ be the normalized transmission in the [speed proof](speed.md), with coordinate $\zeta=a-ih$ at the right pole. Reflection preserves the magnitude of the derivative at $a+ih$ because the zero-phase off-diagonals change sign under conjugation and enter $F$ in pairs. Since $w=e^{i\zeta}$, $|F_\zeta|=|w|\ |\mathfrak a'(w)|$. The [corrected residue conversion](norming.md) gives

$$
e^{\kappa s}=
\frac{|\gamma|}{2\sin a\ |F_\zeta|}\ |\Delta_b(w)|^{-2}.
$$

The [verifier](visibility.py) reuses both meshes of the 64 speed panels and the two endpoint disks. In each disk it takes the derivative radii from the discrete Cauchy sum in the speed proof, dividing the rescaled derivative bounds by 0.016. It computes $C_{12}$ at the disk centre using the same normalized midpoint recurrence, then restores the factor $\exp(4\sin\zeta)$.

For the additional error bound the disks lie in $0.238<a<0.251$, $|h|<0.085$. The Hermitian growth exponent for the unnormalized central transfer is bounded by

$$
8\left(\tfrac12(0.251)(1.004)+\tfrac12(0.126)(0.043)\right)<1.04 .
$$

The transfer norm is below 3. The generator derivative has norm below 0.6 by differentiating its diagonal $\tfrac12\sin\zeta$ and coupling $-if\cos(\zeta/2)$, with $f\le1/2$. Duhamel’s formula gives derivative norm below $8(0.6)3<16$. For disk radius $\rho$ and speed-proof transfer reserve $e_n$, use coordinate error $3e_n+10^{-8}+16\rho$. The same reserve for the shorter normalized packet follows from the 32-unit bound. The extra $10^{-8}$ covers the restored scalar, computed with the certificate’s 32-term fixed-point exponential after two halvings and two squarings. The halved arguments have modulus below 1.1 and the products have modulus below 4. The central entry at the other height is its negative conjugate.

Bound both $e^{\kappa s}$ and its reciprocal, using Section 2 and the ellipse on the **same** disk. For a common displacement bound $D<12$ on that disk, the worst reading is at distance $D$ by evenness and monotonicity. Bound both positive endpoint terms of $W(D)$ from below using the lower angle, $\kappa\ge\sin a$, and $\arctan x\ge x-x^3/3$. The extrema in the table are rounded outwards after the disk calculations.

| Mesh | Upper bound on both moduli | Upper bound on absolute shift | Lower bound on matched fraction |
|---|---:|---:|---:|
| Coarse | 1.041100 | 6.8810 | 0.368636 |
| Fine | 1.039000 | 6.8108 | 0.369898 |

The two integer implementations agreed on the normalized central entries for all 132 disks. They share the analytic error assumptions. Run **python3 visibility.py** after the speed verifier. A separate [floating-point forecast](data/outgoing.json) gives a phase-14 shift near 4.86716 and matched fraction near 0.39635.

## 4. One prescribed speed, including either endpoint

Fix any $b_0$ in the velocity image. Sample the line $X=b_0t$ at $t_j=32^j$. Choose one inward direction and speeds $b_j=b_0\pm1/t_j$ for all sufficiently large $j$. For input $j$ the pulse is within eight units of the receiver. Every earlier selected input is at least $32-6.8108>25$ units away. The near window contains four units on either side of the pulse. The far window lies outside the central thirteen units. The elementary profile bounds with $a\in(0.238,0.251)$ give fractions above 0.25 and below 0.01 respectively. The uniform error eventually preserves a gap greater than 0.02. Each observation is available at deadline $(1+b_0)t_j+12$. This packs order $\log T$ labels.

For the upper bound cover the finite early history and the continuous shapes and shifts to fixed precision. For each sign of $r=b-b_0$, use geometric bins in $|r|$ down to a constant times $1/T$ and one smaller bin at zero. The derivative in log relative speed at fixed shape and shift has magnitude $|rt W'(-rt-s)|$, uniformly bounded by exponential tails and the shift bound. The innermost bin uses the ordinary translation derivative. Taking the uniform remainder smaller than a fixed part of the tolerance gives order $\log T$ labels. The bit conclusion follows even for the sparse schedule. It concerns a fixed receiver and the full preparation interval. The matched preparation alone would require no label.
