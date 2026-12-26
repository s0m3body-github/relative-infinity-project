# A uniform limit for the measured charge

*Revised argument for specialist review · [Normalization correction](norming.md) · [Consequence for labels](coefficient.md) · [First draft](https://github.com/s0m3body-github/relative-infinity-project/blob/8c5b03d28dfa79d5e87f04b23a82d086997927cc/foundations/hidden_phase/review/uniform.md)*

## 1. Uniform aperture theorem under scattering hypotheses

Consider the massive Thirring equation on the real line in laboratory coordinates with characteristic speed one,

$$
i(u_t+u_x)=v-|v|^2u,\qquad i(v_t-v_x)=u-|u|^2v .
$$

At time zero both components equal $K[g(x)+e^{i\theta}(g(x-12)+g(x+12))/2]$, where $g(x)=\exp[-1/(1-(x/4)^2)]$ for $|x|<4$ and zero otherwise. Take $K>0$, $K^2\int g^2=0.8$ and $\theta\in I=[13\pi/16,15\pi/16]$. The supports are disjoint, and the conserved charge is 2.4. The window reading $Y_\theta(t,X)$ is the integral of $|u|^2+|v|^2$ from $X-12$ to $X+12$, divided by 2.4.

The [spectral certificate](../hidden-phase/certificate.md) supplies a pair of simple poles $w_R=e^{h+ia}$ and $w_L=e^{-h+ia}$ in the upper half-plane of the variable $\lambda^{-2}$, with $0.19<a<0.30$ and $0.045<h<0.105$. Here $h$ denotes the **positive magnitude** of the rapidity. The right mover has speed $b=\tanh h$. Write $\kappa=\cosh h\sin a$ and

$$
f_\theta(y)=\arctan[\tan(a/2)\tanh(\kappa y)],\qquad
W_\theta(y)=\tfrac53[f_\theta(y+12)-f_\theta(y-12)] .
$$

**Claim.** Given the spectral certificate and the finite-time scattering identities in Section 2, there exists a bounded continuous shift $s_\theta$ on the whole closed phase interval for which

$$
\lim_{t\to\infty}\ \sup_{\theta\in I,\ 0.04t\le X\le0.11t}
 |Y_\theta(t,X)-W_\theta(X-b_\theta t-s_\theta)|=0 .
$$

The supremum permits arbitrary real centres. For tail measurements at $x$ use the enlarged ray interval $\nu=x/t\in[0.02,0.13]$. It contains both endpoints of all these apertures eventually. The argument estimates the charge and makes no claim of a uniform pointwise field rate.

**Plan.** Take any sequence of late times, phases and rays. Identify the possible weak limits of a suitably normalized scattering row. An invertible scaled residue system and a weighted positivity estimate rule out a divergent normalization. A first-column cancellation then controls the measured boundary value. No uniform version of a long-time soliton theorem is assumed.

## 2. Finite-time inputs and norming constants

Use $(u,-v)$ in [Saalmann, equations (2.5)–(2.24)](https://arxiv.org/pdf/1807.00623#page=4). The spectral variable below is $z=\lambda^{-2}$ with real boundary coordinate $\xi$. Write $m=(m_1,m_2)$ for the first row of the normalized meromorphic matrix at $(t,x)$. Its constant at infinity is $e=(1,0)$. For the initial reflection coefficient $r$ the boundary convention is

$$
m_+=m_-J,\quad J=\begin{pmatrix} A&u_0\\ l_0&1\end{pmatrix},
\quad A=1+\xi|r|^2,\quad
u_0=\bar r e^{-it\phi},\quad l_0=\xi r e^{it\phi},
$$

$$
\phi(\xi)=\tfrac12[(\nu-1)\xi-(\nu+1)/\xi].
$$

Use $c_j$ for the **residue matrix parameter**. The direct upper residue after removing the exponential is $w_j c_j$. At $w_j$ only $m_1$ has a pole with residue $w_j q_j m_2(w_j)$. At $\bar w_j$ only $m_2$ has one with residue $-\bar q_j m_1(\bar w_j)$. The factors are

$$
q_j=c_j\exp[\tfrac i2(w_j-w_j^{-1})x-\tfrac i2(w_j+w_j^{-1})t].
$$

We use the jump and tail identity in [RHP 2.5 and (2.24)](https://arxiv.org/pdf/1807.00623#page=7), including $m_1(0)=\exp[-\tfrac i2\int_x^\infty(|u|^2+|v|^2)]$. At each fixed time subtract the constant and rational principal parts from the row. The remainder is in the two half-plane Hardy spaces $H^2_\pm$. Indeed the normalized row is continuous up to the real boundary including zero and differs from its constant by $O(1/z)$ at infinity. After pole subtraction, integrate the square on horizontal lines, using boundedness on each closed bounded half-disk and the decay outside it. All these estimates may depend on the fixed time. See [Pelinovsky and Saalmann, Lemmas 5–6 and (4.1)–(4.3)](https://arxiv.org/pdf/1801.00039#page=7) for the Jost construction. Only the finite-time representation with poles is used.

**Uniform pole data.** The simple separated roots vary continuously by the implicit function theorem. At each root the two Jost columns in (2.7) are nonzero and proportional. Each is continuous in the phase and root by the compact-support transfer equation at time zero. Locally take a ratio in any component with nonzero denominator. These ratios agree on overlaps and give a continuous nonzero $\gamma_j$. Simplicity gives $\alpha'(\lambda_j)\ne0$. The [two column normalizations](norming.md) give

$$
C_j=\gamma_j/\alpha'(\lambda_j),\qquad D_j=-2C_j/\lambda_j^4,\qquad
c_j=D_j/w_j=-2C_j/\lambda_j^2.
$$

Here $D_j$ is the direct coefficient. The second transformed Jost column includes $\lambda_j$, so the reflected residue is $-\bar c_j$ after stripping its exponential. This corrects the [earlier conversion](https://github.com/s0m3body-github/relative-infinity-project/blob/31c28f3ed0ed4ed569c6eda3d49c2b5fa470dfd9/foundations/hidden_phase/review/uniform.md#2-finite-time-inputs-and-norming-constants). Compactness bounds both $|c_j|$ and $1/|c_j|$.

## 3. Uniform control of the real-axis data

Here is a direct check for the stated compact input. Let $R=\max(|\lambda|,|\lambda|^{-1})$ and use a real or imaginary $\lambda$. On each bump remove its constant phase by diagonal unitary conjugation. In [the certificate’s variable](../hidden-phase/certificate.md#2-closing-the-contour-and-excluding-the-tails) $\lambda=-e^{-i\zeta/2}$ put $r_0=\sin(\zeta/2)$ and $c_0=\cos(\zeta/2)$. These are distinct from the reflection and norming coefficients. For large $R$ both moduli are comparable to $R$. Write $F$ for the smooth nonnegative bump amplitude in either component. The generator is

$$
c_0\begin{pmatrix}r_0&-iF\\-iF&-r_0\end{pmatrix}.
$$

With $J_0$ the real skew matrix having lower left entry 1, use the basis $\exp(J_0\chi)$, where $\chi=-\tfrac i2\mathrm{atanh}(F/r_0)$. It is the identity at both ends. Direct conjugation gives diagonal rates $\pm d_F$, with $d_F=c_0r_0\sqrt{1-F^2/r_0^2}$, and the added coupling $-J_0\chi'$. On the two axes the rates are imaginary for sufficiently large $R$. Uniformly on the bumps, $|d_F|$ is comparable to $R^2$, $d_F'=O(1)$ and $|\chi'|+|\chi''|=O(R^{-1})$.

After extracting the diagonal evolution, odd ordered terms of degree at least three sum to $O(R^{-3})$ by the exponential series with integrated coupling $O(R^{-1})$. The first term integrates $\chi'\exp(\pm2\int^x d_F)$. Divide by $\pm2d_F$ and integrate by parts. The boundary terms vanish and the derivative of the quotient is $O(R^{-3})$ on the fixed support. Diagonal corrections start at second order. Gaps contribute phases only. Multiplying the three transfers leaves the off-diagonal coefficient $O(R^{-3})$ and transmission of modulus $1+O(R^{-2})$.

By (2.14), $r(\xi)=\lambda\beta(\lambda)/\alpha(\lambda)$ with $\xi=\lambda^{-2}$. Consequently $r(\xi)=O(|\xi|)$ at zero and $O(|\xi|^{-2})$ at infinity, uniformly. On finite annuli use continuous dependence of the initial transfer and absence of resonances. Thus $r,\xi r$ vary continuously in $L^2$ and in supremum norm, and both vanish at zero and infinity. Equation (2.16) and compactness give $\inf_{\theta,\xi} A>0$. In particular $J$ is bounded, $J-I$ is uniformly bounded in $L^2$, and the jump tends uniformly to the identity at either end. No estimate for a reciprocal reflection coefficient is needed.

## 4. Weak limits and the exterior diagonal jump

Take $t_n\to\infty$ with phases and rays converging after extraction. For bounded normalizations write

$$
m_{n,\pm}=\sigma_n e+P_n+p_{n,\pm}.
$$

Here $\sigma_n\in[0,1]$ scales the entire row, $P_n$ sums the scaled principal parts, and the residues and Hardy terms are bounded in their scalar and $H^2_\pm$ norms. Section 6 first enforces this by division. Extract limits of $\sigma_n$, poles and residues. Thus $P_n$ converges strongly in $L^2$. The Hardy terms have weak limits in their own spaces. Interior evaluations converge locally uniformly by the Cauchy kernels. Denote the limiting meromorphic row by $m$ and the limiting constant by $\sigma_{\ast}e$.

With Fourier kernel $e^{-i\xi k}$ the upper Hardy space has positive frequencies and the lower one negative. On compact intervals where $\phi_n'$ stays positive, a bounded $H^2_+$ sequence multiplied by $e^{it_n\phi_n}$ tends weakly to zero locally. Indeed project a smooth test function times $e^{-it_n\phi_n}$ onto positive frequencies. For $k>0$ the absolute phase derivative is at least $c(t_n+k)$. Two integrations by parts give $O((t_n+k)^{-2})$. The projection tends to zero in $L^2$. Reverse signs for the lower space. Uniformly convergent continuous amplitudes follow by approximation. Constants and converging rational terms use ordinary nonstationary phase.

Write $U(q),L(q)$ for unit upper and lower triangular matrices with off-diagonal entry $q$. Then

$$
J=U(u_0)L(l_0)=L(l_0/A)\ \mathrm{diag}(A,A^{-1})\ U(u_0/A).
$$

For the limiting ray set $\xi_0=\sqrt{(1+\nu)/(1-\nu)}$. On $0<|\xi|<\xi_0$ the derivative is positive. Pass to the weak limit in $m_-U(u_0)=m_+L(-l_0)$. On $|\xi|>\xi_0$ it is negative. Use $m_-L(l_0/A)\ \mathrm{diag}(A,A^{-1})=m_+U(-u_0/A)$. Test away from the three excluded points before taking the limit. The resulting jump is the identity inside and diagonal outside, almost everywhere.

With the limiting data define

$$
\Delta(z)=\exp\left[\frac1{2\pi i}
  \int_{|\xi|>\xi_0}\frac{\log A(\xi)}{\xi-z}\ d\xi\right],
\qquad G=\mathrm{diag}(\Delta,\Delta^{-1}).
$$

The exterior logarithm is real, bounded and in $L^1\cap L^2$. Its Cauchy integral has real part bounded by half the supremum by the Poisson formula. Hence $G,G^{-1}$ are bounded. Subtracting the identity gives Hardy functions by the $L^2$ Cauchy estimate and the exponential difference formula. The boundary ratio of $\Delta$ is $A$ outside and one inside, with $\Delta(\bar z)=1/\overline{\Delta(z)}$.

## 5. The scaled residue lemma

**Lemma.** For any convergent subsequence of the normalized data in Section 4, $\sigma_{\ast}=0$ forces the limiting row and every limiting residue to vanish. This includes divergent right-pole amplitudes.

The product $mG^{-1}$ has only its constant and principal parts. Indeed subtract those on both sides. For a pole in a half-plane the remaining term involves the difference quotient of a bounded analytic multiplier at the pole. This is locally bounded there and decays as $O(1/z)$. Terms with poles outside the half-plane are already Hardy functions. The two Hardy remainders have identical traces by Section 4, hence zero by orthogonality.

The absolute factors are $|q_j|=|c_j|\exp[-\kappa(x-b_jt)]$ with $b_R=b$ and $b_L=-b$. The left factor tends uniformly to zero in the enlarged positive cone. Each residue uses only the other component, regular at that pole. Its value converges at the moving pole by the off-axis Hardy convergence and separation of the other poles. Consequently both left residues vanish.

For $w=w_R$, divide the right equations by $1+|q_{R,n}|$ **before** passing to the limit. Extract

$$
d=\lim (1+|q_{R,n}|)^{-1},\qquad p=\lim q_{R,n}/(1+|q_{R,n}|).
$$

Then $d+|p|=1$. Put $q=p/\Delta(w)^2$ and write $mG^{-1}=(\sigma_{\ast}+B/(z-w),C/(z-\bar w))$. The upper residue of $m_1$ is $B\Delta(w)$ and the regular value of $m_2$ there is $C/[(w-\bar w)\Delta(w)]$. The reflected identity for $\Delta$ gives the lower equation. Thus

$$
d B=wq\frac{C}{w-\bar w},\qquad
d C=-\bar q\left(\sigma_{\ast}+\frac{B}{\bar w-w}\right).
$$

Put $R_q=|q|^2/[4(\mathrm{Im}\ w)^2]$. The determinant $D=d^2+wR_q$ has real part bounded below by a positive constant times $d^2+|p|^2\ge1/2$. This uses pole separation, $\mathrm{Re}\ w>0$ with a common margin and the common upper bound on $|\Delta|$. Explicitly

$$
B=\frac{\sigma_{\ast} w(w-\bar w)R_q}{D},\qquad
C=-\frac{\sigma_{\ast} d\bar q}{D}.
$$

When $d=0$ these give $B=\sigma_{\ast}(w-\bar w)$ and $C=0$. In particular every homogeneous limit is zero. In general the analytic continuation of the limiting first component to zero equals $\sigma_{\ast}\Delta(0)(d^2+\bar wR_q)/D$. Section 7 justifies evaluating the original sequence there.

## 6. A uniform bound excludes concentration

We now prove boundedness of the lower Hardy norms and residues for all sufficiently late rays in the enlarged cone and all phases. If it failed we could find $t_n\to\infty$ along which

$$
L_n=1+\Vert p^{\mathrm{orig}}_{n,-}\Vert_2+
       \sum_j|\mathrm{residue}^{\mathrm{orig}}_{n,j}|\to\infty .
$$

Include all upper and lower residues. Set $\sigma_n=1/L_n$ and divide the whole row. The lower norm and residues are now bounded. The upper norm is also bounded since

$$
p_{n,+}=p_{n,-}J_n+(\sigma_ne+P_n)(J_n-I).
$$

Use the bounds on $J_n,J_n-I$ and the separated rational terms. Apply Sections 4–5 with $\sigma_{\ast}=0$. All normalized residues tend to zero and the two Hardy rows tend weakly to zero on the extracted subsequence. Hence $P_n\to0$ strongly in $L^2$, and the second term on the right is $o_{L^2}(1)$.

**A weight independent of time.** On a fixed annulus take $H=\mathrm{diag}(1,|\xi|)$. For $\xi>0$ the product $J_n H$ is Hermitian with determinant $\xi$ and first diagonal entry $A_n>0$. For $\xi<0$ the off-diagonal entries of its Hermitian part cancel, leaving $\mathrm{diag}(A_n,|\xi|)$. Choose the annulus so that outside it $\Vert J_n-I\Vert<1/2$ uniformly. On two adjacent compact transition bands interpolate smoothly by convex combinations from $H$ to $I$, using $I$ all the way to zero and infinity. Call this single smooth weight $K$. The bounds in Section 3 and the annular determinants give

$$
(J_n K+KJ_n^{\ast})/2\ \ge\ c I
$$

for a common $c>0$. The oscillating factors have modulus one, so this also holds at the moving stationary points.

For the orthogonal Hardy projections $\Pi_\pm$, the operator $\Pi_+K\Pi_-=\Pi_+[K,\Pi_-]$ is compact. In Fourier coordinates its squared kernel integral is bounded by a constant times $\int |k|\ |\widehat{K-I}(k)|^2\ dk$, finite because $K-I$ is smooth with compact support. Apply it componentwise to the lower row, with the real diagonal weight. Weak convergence and compactness make the cross term vanish. Thus

$$
c\Vert p_{n,-}\Vert_2^2
\le\mathrm{Re}\int p_{n,+}Kp_{n,-}^{\ast}\ d\xi+o(1)=o(1).
$$

This contradicts $\sigma_n+\Vert p_{n,-}\Vert_2+\sum_j|\mathrm{residue}_{n,j}|=1$. Both unscaled Hardy rows and all residues are therefore uniformly bounded. We may repeat Sections 4–5 on arbitrary sequences with $\sigma_n=1$.

## 7. The first-column cancellation at zero

This step uses Hajduch’s observation. A boundary value is generally uncontrolled by weak Hardy convergence. The particular jump for the measured component removes the singular kernel.

Use the unscaled rows and suppress $n$ temporarily. Write $a_\pm=m_{1,\pm}$ and $b_\pm=m_{2,\pm}$. Since the second component has no constant at infinity, Section 6 and pole separation give $\Vert b_+\Vert_2\le C$ uniformly. Multiplying out the jump gives

$$
b_+=b_-+\bar r e^{-it\phi}a_-,\qquad
a_+-a_-=\xi r e^{it\phi} b_+ .
$$

The upper trace in the second identity matters. Let $p_1$ be the first analytic remainder after subtracting the constant and all rational principal parts. Its jump is $a_+-a_-$, so the Cauchy representation for $y>0$ is

$$
p_1(iy)=\frac{1}{2\pi i}
   \int_{\mathbb R}\frac{\xi}{\xi-iy}\  r(\xi)e^{it\phi(\xi)} b_+(\xi)\ d\xi .
$$

Here $r b_+\in L^1$ by Cauchy–Schwarz. The multiplier has modulus at most one. On $|\xi|<\delta$ the absolute integral before the factor $1/(2\pi)$ is at most $\sqrt{2\delta}\Vert r\Vert_\infty\Vert b_+\Vert_2$. Dominated convergence at each fixed preparation, time and ray identifies $p_1(0)$ with the same integral with multiplier one, using the given continuous limit. We have taken the limit from the upper half-plane.

**A uniform modulus.** Subtract the two integrals and use $\xi/(\xi-iy)-1=iy/(\xi-iy)$. Since $\int_{\mathbb R}y^2/(\xi^2+y^2)\ d\xi=\pi y$, this gives

$$
|p_1(iy)-p_1(0)|
\le \frac{\Vert r\Vert_\infty\Vert b_+\Vert_2}{2\pi}\sqrt{\pi y}.
$$

The rational terms cost $O(y)$ uniformly for small $y$ by Section 6 and pole separation. For fixed small $y$ the extracted sequence converges at $iy$. Its limiting first component from Section 5 extends continuously across zero because the scalar jump is supported away from zero. The uniform modulus now permits $y\downarrow0$, proving convergence at zero. No norm of $r/\xi$ is required.

The [rational checks](jump.py) include 360 first-column cases and 114 systems with transformed residues. Replacing the upper trace by the lower one fails in 184 cases. The tests verify finite algebra only.

## 8. The continuous shift and the actual aperture charge

Write $\Delta_{\theta,\nu}$ for Section 4’s factor at the actual parameters. By Section 3, $\log A$ is uniformly bounded and has an integrable common majorant in the exterior. The two integration endpoints vary continuously with $\nu$ and stay away from zero. The kernels at zero and the moving poles are bounded on this region by separation. Dominated convergence therefore gives joint continuity of these factor values. Their moduli are bounded above and away from zero, and $|\Delta_{\theta,\nu}(0)|=1$. Set

$$
c_{\mathrm{eff}}(\theta,\nu)=c_R(\theta)/\Delta_{\theta,\nu}(w)^2,\qquad
s(\theta,\nu)=\frac{1}{2\kappa}
\log\frac{|w|\ |c_{\mathrm{eff}}(\theta,\nu)|^2}{4(\mathrm{Im}\ w)^2}.
$$

With the Section 2 convention, $s$ is bounded and continuous. It differs from the earlier formula evaluated with $D_R$ by $-\log|w|/\kappa$. Define $L_\theta(y)=2a-4f_\theta(y)$ and $u_{\ast}=\exp[-2\kappa(x-bt-s(\theta,\nu))]$. With the actual finite factors, the quotient in Section 5 is

$$
\frac{1+e^{-ia}u_{\ast}}{1+e^{ia}u_{\ast}}
=\exp[-iL_\theta(x-bt-s(\theta,\nu))/2].
$$

Indeed $u_{\ast}=|w||q_R/\Delta(w)^2|^2/[4(\mathrm{Im}\ w)^2]$. Divide numerator and denominator by $(1+|q_R|)^2$ to see the same continuous limit even at $d=0$. On any sequence of late times, phases and rays, the original entry and the following model have equal subsequential limits by Sections 4–7. A sequence of discrepancies bounded away from zero is therefore impossible. Uniformly,

$$
m_1(t,x;0)=
\Delta_{\theta,\nu}(0)\exp[-iL_\theta(x-bt-s(\theta,\nu))/2]+o(1).
$$

Freeze the shift at $s_\theta=s(\theta,b_\theta)$. For bounded $|x-bt|$, $\nu-b$ tends to zero uniformly. Outside a large fixed band both translated tails approach the same respective endpoint uniformly by bounded shifts and common exponential decay. Take the band large first.

At $X-12$ and $X+12$ the rays differ by $24/t$, so uniform continuity makes the ratio of the two scalar factors tend to one. The measured phasor ratio equals $e^{-iQ/2}$ by (2.24), where $Q$ is the aperture charge. The model ratio has charge $2.4W_\theta(X-bt-s_\theta)$. Both charges lie in $[0,2.4]$, since the model carries $4a<1.2$. For any two values there,

$$
|Q_1-Q_2|\le\frac{1.2}{\sin(0.6)}
   |e^{-iQ_1/2}-e^{-iQ_2/2}|.
$$

This follows from the chord length $2\sin(|Q_1-Q_2|/4)$ and concavity on $[0,0.6]$. Dividing by 2.4 proves the uniform claim. It gives the missing hypothesis of the [coefficient theorem](coefficient.md) without a quantitative onset time. Independent review of the scattering conventions and the proof is still sought.
