# A uniform limit for the measured charge

*Proposed proof for independent review · [Question for the reviewer](question.md) · [Consequence for labels](coefficient.md)*

## 1. What needs to converge

Predicting a fixed-width window requires the difference of two **tail charges**. This suggests working at one spectral point, zero. We can avoid estimates of the field at every point to a specified algebraic order. The following is a proposed additional argument, separate from the individual asymptotics used in [the paper](../paper.md).

**Claim under the scattering inputs below.** For the compact interval $I$ and every installed array window, with the normalization of Section 7, there is a continuous finite shift $s_\theta$ such that

$$
\lim_{t\to\infty}\ \sup_{\theta\in I,\ 0.04t\le X\le0.11t}
 |Y_\theta(t,X)-W_\theta(X-b_\theta t-s_\theta)|=0 .
$$

We allow arbitrary real centres here. For the tail calculation let $x/t=v$ range over $[0.02,0.13]$. This contains both ends of all the windows for sufficiently large $t$. The narrower aperture problem requires no uniform approximation on the whole line.

**Inputs to audit.** Use the [spectral certificate](../certificate.md) and [Saalmann, Theorem 2.4 and equations (2.14)–(2.24)](https://arxiv.org/pdf/1807.00623#page=6) with the paper's field sign change. Write $w_j=\lambda_j^{-2}$ for the two upper poles, $c_j$ for their initial transformed constants and $r$ for the initial real-line reflection coefficient. The following are the precise requirements.

- Two simple separated poles stay away from the real axis. Their constants vary continuously and never vanish. The velocities have opposite signs bounded away from zero. Write $w=w_R=e^{|h|+ia}$ and $b=\tanh|h|$ for the right mover.
- As $\theta$ varies, $r$ and $\xi r$ vary continuously in $L^2(\mathbb R)$ and in the space of continuous functions vanishing at infinity. Both vanish at zero. Also $r/\xi$ varies continuously in $L^2$ near zero. The function $A=1+\xi|r|^2$ is strictly positive.
- At each fixed time and position take the normalized first row of the actual scattering solution. After subtracting its constant and all principal parts, its restrictions have Hardy $H^2$ boundary values in the two half-planes. Use its continuous limit at zero and the tail identity (2.24). No bound on those Hardy norms uniform in time is assumed.

For the last input, boundedness on compact parts of the closed half-planes after removing poles and $O(1/z)$ decay at infinity suffice, with constants allowed to depend on the solution at that time. Integrate the square along horizontal lines. These are the normalized Jost conditions used here. See [Pelinovsky and Saalmann, Sections 2 and 4](https://arxiv.org/pdf/1801.00039#page=10) for the construction and [RHP 2.5 with poles](https://arxiv.org/pdf/1807.00623#page=7). The soliton-free inverse theorem alone would not justify a two-pole claim.

## 2. The real-axis data and the weak limit

Here is a direct tail check for the second input in this particular family. Put $R=\max(|\lambda|,|\lambda|^{-1})$. On either spectral axis, for large $R$, the diagonalization of [certificate §2](../certificate.md#2-closing-the-contour-and-excluding-the-tails) has purely imaginary diagonal rates $\pm d_f$, with $|d_f|$ comparable to $R^2$. The inserted off-diagonal amplitude $\chi'$ and its first spatial derivative are $O(R^{-1})$, and $d_f'=O(1)$. These follow from the displayed square root and inverse hyperbolic tangent there, with smooth compact bumps. Constant unitary phase changes preserve the bounds.

In the interaction representation the odd terms of order three and higher sum to $O(R^{-3})$ by the ordered exponential series. In the first term integrate $\chi'\exp(\pm2\int^x d_f)$ by parts, dividing by $\pm2d_f$. Endpoint terms vanish. This gives the same order. Gaps contribute phases only. Diagonal corrections start at second order. Thus the original off-diagonal transition is $O(R^{-3})$ and the transmission stays bounded away from zero in both tails. By (2.14), $r(\xi)=O(|\xi|)$ at zero and $O(|\xi|^{-2})$ at infinity, since $\xi=\lambda^{-2}$. These bounds are uniform. On finite annuli use continuous dependence of the spatial transfer and absence of resonances. This proves the claimed continuity by truncation, including the weighted norm at zero. Positivity follows from (2.16) and has a uniform margin by compactness.

**Boundary convention.** Write $m$ for the first row and $e=(1,0)$. On the real line the upper and lower traces satisfy $m_+=m_-J$, where

$$
J=\begin{pmatrix} A&u\\ l&1\end{pmatrix},\qquad
u=\bar r e^{-it\phi},\quad l=\xi r e^{it\phi},\quad
\phi=\tfrac12[(v-1)\xi-(v+1)/\xi].
$$

Take an arbitrary sequence $t_n\to\infty$ with phases and rays converging after extraction. For either normalization used below write

$$
m_{n,\pm}=\lambda_n e+P_n+p_{n,\pm}.
$$

Here $\lambda_n$ is a real scaling factor in $[0,1]$ unrelated to the spectral parameter, $P_n$ is the sum of principal parts with bounded coefficients, and $p_{n,\pm}$ are bounded in $H^2_\pm$. We will first guarantee these bounds by division, then remove the division. Extract limits of $\lambda_n$, poles and residues. Thus $P_n$ converges strongly in $L^2$. The Hardy terms have weak limits in their own spaces. Point evaluations of the analytic Hardy terms converge locally uniformly off the line by their Cauchy kernels. Denote the resulting meromorphic row by $m$ and the limiting constant by $\lambda_*e$.

## 3. Which part of the jump survives?

Use Fourier kernel $e^{-i\xi k}$. The upper Hardy space has positive frequencies and the lower one negative. On a compact interval away from zero and the two stationary points, a bounded sequence from $H^2_+$ multiplied by $e^{it_n\phi_n}$ tends weakly to zero locally if $\phi_n'$ stays positive there. For $H^2_-$ use a negative phase derivative instead.

Indeed, test against a smooth compactly supported function. The opposite-frequency projection of the oscillating test amplitude tends to zero in $L^2$. Two integrations by parts on that half of frequency space bound the Fourier transform by $C(t_n+|k|)^{-2}$, since the phase derivatives are uniformly controlled on the support. Duality gives the assertion. Fixed bounded continuous amplitudes follow by approximation on the support. The same holds for uniformly convergent amplitudes. Constant and converging rational terms vanish in the oscillating products by the ordinary nonstationary phase argument.

Write $U(q),L(q)$ for unit upper and lower triangular matrices with off-diagonal entry $q$. The identities to check are

$$
J=U(u)L(l)=L(l/A)\ \mathrm{diag}(A,A^{-1})\ U(u/A).
$$

For the limiting ray set $\xi_0=\sqrt{(1+v)/(1-v)}$. On $0<|\xi|<\xi_0$ the derivative is positive. Pass to the weak limit in $m_-U(u)=m_+L(-l)$. On $|\xi|>\xi_0$ the derivative is negative. Use $m_-L(l/A)\ \mathrm{diag}(A,A^{-1})=m_+U(-u/A)$. All nonoscillating coefficients converge locally uniformly. Thus the limiting jump is the identity inside and the displayed diagonal outside. The excluded three points have zero measure. Possible concentration of norm is addressed in Section 5.

**Scalar factor.** With the limiting data define

$$
\Delta(z)=\exp\left[\frac1{2\pi i}
  \int_{|\xi|>\xi_0}\frac{\log A(\xi)}{\xi-z}\ d\xi\right],
\qquad G=\mathrm{diag}(\Delta,\Delta^{-1}).
$$

The logarithm restricted to the exterior is real, bounded and in $L^1\cap L^2$. The real part of its Cauchy integral is bounded by half the supremum via the Poisson kernel. Thus $G,G^{-1}$ are bounded, and $G-I,G^{-1}-I$ are in the two Hardy spaces by the $L^2$ Cauchy estimate and the exponential difference formula. The boundary ratio of $\Delta$ is $A$ outside and one inside. Also $\Delta(\bar z)=1/\overline{\Delta(z)}$. The values at zero and at the moving poles depend continuously on the phase and the ray by dominated convergence. In particular $|\Delta(0)|=1$.

## 4. The retained residue may be arbitrarily large

By the jump just derived, $mG^{-1}$ has only its constant and its principal parts. To see this, subtract them on both sides. The analytic remainders belong to the two Hardy spaces. For a pole in a half-plane, the subtracted term involves the difference quotient of a bounded analytic multiplier at that pole, which is bounded locally and decays as $O(1/z)$. The two remaining traces coincide, so their common $L^2$ function has both frequency signs and is zero.

In the original variables define the right-pole factor $q_n$ as in [paper §6](../paper.md#6-from-two-poles-to-one-measured-pulse). Its modulus is $|c_{R,n}|\exp[-\kappa_n(x_n-b_nt_n)]$. The left factor tends uniformly to zero in the enlarged positive cone. For each upper pole only component one has a residue, and its equation uses the value of the regular second component there. At each conjugate pole the roles reverse. Evaluations of these regular components converge by the off-axis convergence in Section 2, including at the varying poles. Both left residues therefore vanish.

For the right pole pass to a subsequence on which

$$
d=\lim (1+|q_n|)^{-1},\qquad
p=\lim q_n/(1+|q_n|)
$$

exist. Here $d+|p|=1$. Divide the two original residue equations by $1+|q_n|$ before taking limits. Write $q=p/\Delta(w)^2$. The first component of $mG^{-1}$ has residue $B$ at $w$, the second has residue $C$ at $\bar w$. Equations (2.22) give exactly

$$
d B=wq\frac{C}{w-\bar w},\qquad
d C=-\bar q\left(\lambda_*+\frac{B}{\bar w-w}\right).
$$

One power of $\Delta(w)^{-1}$ comes from the residue and one from the regular component. The reflection identity for $\Delta$ gives the conjugate coefficient. The determinant is

$$
d^2+wR,\qquad R=\frac{|q|^2}{4(\mathrm{Im}\ w)^2}.
$$

Its real part is positive even at $d=0$ since $\mathrm{Re}\ w>0$. Hence a zero normalization forces a zero limit. For general normalization the meromorphic answer continued to zero has first component

$$
m_1(0)=\lambda_*\Delta(0)\frac{d^2+\bar wR}{d^2+wR}.
$$

This formula for the limiting row still needs a justification at the boundary point zero for the original sequence. The [exact algebra tests](jump.py) include $d=0$.

## 5. Excluding concentration and evaluating at zero

Suppose along a subsequence that one plus the lower Hardy norm plus the sum of the residue moduli tends to infinity. Divide the entire row by this number. The upper Hardy norm is now bounded as well, by the jump equation, uniform $L^\infty$ bounds on $J$, uniform $L^2$ bounds on $J-I$ and pole separation. The limiting normalization is zero. Sections 3–4 imply all normalized residues tend to zero and the two Hardy rows tend weakly to zero. Consequently

$$
p_{n,+}=p_{n,-}J_n+o_{L^2}(1).
$$

Use a smooth real diagonal weight $K$ equal to $\mathrm{diag}(1,|\xi|)$ on a fixed closed annulus and the identity near zero and infinity. The Hermitian part of $J_n\ \mathrm{diag}(1,|\xi|)$ has positive first diagonal entry $A_n$ and determinant $\xi$ for $\xi>0$, or $|\xi|A_n$ for $\xi<0$. Choose the annulus so that $J_n$ is uniformly close to the identity outside it. Interpolate by convex combinations in fixed transition bands there. Compactness and the positive lower bound on $A_n$ give $\mathrm{Re}(J_n K)\ge cI$ in the Hermitian sense for some common $c>0$.

Now the map from positive to negative frequencies given by multiplication by $K-I$ followed by projection is compact. In Fourier variables its squared kernel integral is bounded by a constant times $\int |k|\ |\widehat{K-I}(k)|^2\,dk$, finite by smooth compact support. Orthogonality handles the identity term. Thus

$$
c\Vert p_{n,-}\Vert_2^2
\le\mathrm{Re}\int p_{n,+}Kp_{n,-}^*\,d\xi+o(1)=o(1).
$$

This contradicts the normalization. No mass can hide at the stationary points. Return to the unscaled rows and repeat the extraction with $\lambda_*=1$.

**At zero.** Write $g_n=m_{n,-}(J_n-I)=p_{n,+}-p_{n,-}$. The analytic remainder is its Cauchy transform. In $|\xi|<\rho$ the integral of $|g_n/\xi|$ is uniformly small as $\rho\downarrow0$. Apply Cauchy–Schwarz to the bounded local row norm and $\Vert(J_n-I)/\xi\Vert_2$ on this interval, using Section 2. The same bound holds with denominator $\xi-i y$ for $y>0$. Off that interval the Cauchy kernels at $iy$ converge in $L^2$ to the kernel at zero. Thus first approximate zero by $iy$ uniformly, then use interior convergence and let $y\downarrow0$. The rational terms converge directly. This proves the asserted boundary limit.

## 6. From a tail phase to a detector reading

Put $\Delta_{\theta,v}$ for the scalar factor of Section 3 with initial phase $\theta$ and instantaneous ray $v$. Define

$$
c_{\mathrm{eff}}(\theta,v)=c_R(\theta)/\Delta_{\theta,v}(w)^2,\qquad
s(\theta,v)=\frac{1}{2\kappa}
\log\frac{|w|\,|c_{\mathrm{eff}}(\theta,v)|^2}{4(\mathrm{Im}\ w)^2}.
$$

It is a bounded continuous shift. With $f_\theta(y)=\arctan[\tan(a/2)\tanh(\kappa y)]$ define the model tail $L_\theta(y)=2a-4f_\theta(y)$. The rational quotient of Section 4 is the continuous extension to both endpoints of the phase of a single pulse. Indeed for finite $q_n$ put

$$
u=e^{-2\kappa(x-bt-s(\theta,v))}.
\qquad
\frac{1+e^{-ia}u}{1+e^{ia}u}
=\exp[-iL_\theta(x-bt-s(\theta,v))/2] .
$$

On every sequence the actual first entry at zero and the expression below have a common subsequential limit by Sections 2–5. A sequence with discrepancies bounded below would contradict this. Consequently, uniformly for the enlarged cone and phase interval,

$$
M_{11}(t,x;0)=
\Delta_{\theta,v}(0)\exp[-iL_\theta(x-bt-s(\theta,v))/2]+o(1).
$$

We may freeze the shift at $s_\theta=s(\theta,b_\theta)$. For bounded $|x-bt|$, $v-b$ tends to zero uniformly. Outside a large fixed band, both translated tails approach the same respective endpoint uniformly by bounded shifts and the common exponential decay. Take the band large first.

For $x=X\pm12$ the two values of $\Delta_{\theta,v}(0)$ differ by $o(1)$ by uniform continuity. Their ratio tends to one. By (2.24), the ratio of the two measured tail phases is the exponential of $-i/2$ times the **actual aperture charge**. The model ratio gives the same expression with the model charge. There is no branch ambiguity here. Both charges belong to $[0,2.4]$, since the model carries $4a<1.2$ and the field conserves 2.4. The exponential on that interval has a uniformly continuous inverse. Dividing by 2.4 proves the proposed uniform aperture limit.

**Scope for review.** This reasoning concerns integrated intensity. It supplies no quantitative onset or uniform pointwise field rate. Its use of the finite-time scattering normalization, weak limiting jump and weighted norm comparison needs an independent audit. The [lower coefficient](coefficient.md) also has a route using only the original individual asymptotics.
