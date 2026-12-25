# Closed local drive and readout

Independent pencil review by OpenAI Codex (AI), 25 December 2026. I used the supplied Hamiltonian, vector equations and my prior resting-state and rotation derivations in this conversation. I consulted no other work or forecasts and ran no calculations or tests.

## Equations and signs

Here $m=1$, $\lambda=1/3$, $a=0.85$, $C=\cos a$, $n=|U_a|^2$, $D=n(0)=2(1-C)$. Use real spatially uniform couplings and the canonical convention $i u_t=\delta H/\delta u^\dagger$, likewise for $v$. Define
$$
B_u=\|u\|^2,\quad B_v=\|v\|^2,\quad \rho=B_u+B_v,\quad J=B_u-B_v,\quad
S=2\Re(u^\dagger v),\quad R=-2\Im(u^\dagger v),\quad A=g f^2.
$$
Subscript 2 restricts a bilinear to the second component. Since $R=i(u^\dagger v-v^\dagger u)$, its derivatives with respect to the two conjugate fields are $iv,-iu$. Thus
$$
\begin{aligned}
(\partial_t+\partial_x)u&=(-i+A)v+i B_v u+i\lambda J_2 P u,\\
(\partial_t-\partial_x)v&=(-i-A)u+i B_u v-i\lambda J_2 P v,\\
f_t&=\pi,&\pi_t&=f_{xx}-(\Omega^2+2gR)f-kq,\\
q_t&=s,&s_t&=-w^2q-kf.
\end{aligned}
$$
Positive $A$ generates the positive real rotation $u\mapsto u\cos b+v\sin b$. The charge equations provide a sign check,
$$
\rho_t=-J_x,\qquad J_t=-\rho_x-2R+2AS ,
$$
also separately for each component. The direct rotation leaves $R$ invariant.

## Local energy and momentum

Write $K=\Im(u^\dagger u_x-v^\dagger v_x)$, $P_m=\Im(u^\dagger u_x+v^\dagger v_x)$ and
$$
h_m=K+S-B_u B_v-\lambda J_2^2/2,\qquad
h_b=(\pi^2+f_x^2+\Omega^2 f^2+s^2+w^2 q^2)/2+k f q .
$$
The two energy balances, assigning the interaction to matter, are
$$
\begin{aligned}
\partial_t(h_m+AR)+\partial_x j_m &= R A_t,\\
\partial_t h_b+\partial_x(-\pi f_x)&=-R A_t,\\
j_m&=-\Im(u^\dagger u_t-v^\dagger v_t)=P_m-\lambda J_2\rho_2 .
\end{aligned}
$$
Indeed time differentiation of $K$ gives the displayed boundary term after integrating by parts locally. The canonical equations cancel the remaining field variations, leaving just the explicit derivative $R A_t$. The bare matter energy has source $-A R_t$. The oscillator energy alone obeys $\partial_t[(s^2+w^2 q^2)/2]=-kfs$. The reciprocal term in the $f$ equation and $\partial_t(kfq)$ close this exchange.

Use momentum generating translations to the right. The local equations are
$$
\begin{aligned}
\partial_t P_m+\partial_x(K-B_uB_v-\lambda J_2^2/2)&=-R A_x,\\
\partial_t(-\pi f_x-s q_x)
+\partial_x\left[\frac{\pi^2+f_x^2+s^2-\Omega^2 f^2-w^2 q^2}{2}-k f q\right]&=R A_x .
\end{aligned}
$$
For example $\partial_t P_m=\partial_x\Im(u^\dagger u_t+v^\dagger v_t)+2\Im(u_t^\dagger u_x+v_t^\dagger v_x)$. The last term equals $\partial_x(S-B_uB_v-\lambda J_2^2/2+AR)-R A_x$. On the real-field side the two terms $kq f_x+kf q_x$ combine into $\partial_x(kfq)$. Thus both totals are conserved with vanishing boundary fluxes. The array has no spatial energy flux of its own. Its canonical momentum $-s q_x$ still enters the translation identity. This identity alone does not establish mechanical recoil of a physical support.

## First local contrast

Assume sufficiently smooth solutions and initial profiles, with $q=Q$ on a neighbourhood of zero, $f=\pi=s=0$, and $u=cU_a,\ v=c\overline{U_a}$. The plateau can have a smooth compact continuation for finite energy. Set $c_2=z=p+i h$, $c_1=1-z$, $h^2=p(1-p)$, so $\|c\|^2=c_1+c_2=1$. The oscillator frequency is denoted by $w$ throughout. A star denotes a resting bilinear,
$$
S_*=2n(C+n/2),\qquad R_*=-n',\qquad J_*=0,\qquad
S_*(0)=2D,\quad R_*(0)=0,\quad R_*'(0)=2D^2.
$$
Let $\Delta$ mean trial minus the $p=0$ solution with the **same** initial array. Inside the plateau the first common terms are
$$
\begin{aligned}
f&=-kQ t^2/2+kQ(\Omega^2+w^2+2gR_*)t^4/24+O(t^6),\\
q&=Q-w^2 Q t^2/2+(w^4+k^2)Q t^4/24+O(t^6),\\
A&=\alpha t^4+A_6(x)t^6+O(t^8),\quad
\alpha=gk^2Q^2/4,\quad A_6=-\alpha(\Omega^2+w^2+2gR_*)/6 .
\end{aligned}
$$
The first material perturbation is a common rotation of angle $\alpha t^5/5$. In the carrier frame the corrections are $c(\overline{U_a},-U_a)\alpha t^5/5$. Consequently $J_2=2p\alpha S_* t^5/5+O(t^6)$. Normalize each component by its initial multiplier $c_j$, continuing through zero weights by the normalized equations. The first differential term is confined to channel 2,
$$
e^{iCt}\Delta(u_2/c_2,v_2/c_2)
=i\mu(x)(U_a,-\overline{U_a})t^6+O(t^7),\qquad
\mu=\lambda p\alpha S_*/15 .
$$
Here the comparison for each normalized channel is to the occupied control envelope. This follows by integrating the opposite projected phase rates. Lower-order transport and density effects are common to both trials.

At the centre write $U=\sum_j u_j$, $V=\sum_j v_j$. Thus
$$
\begin{aligned}
e^{iCt}(\Delta U,\Delta V)/\sqrt D
 &=i z\,\mu(0)(1,-1)t^6+O(t^7),\\
\Delta\log(U/V)
 &=\frac{4\lambda\alpha D}{15}(-p h+i p^2)t^6+O(t^7).
\end{aligned}
$$
For the bilinear the weights are $1-p,p$. The change in $u^\dagger v$ is $-2i p\mu\,\overline{U_a}^{\,2}t^6$ to first order. Therefore
$$
\Delta R=r_6(x)t^6+O(t^7),\qquad
r_6(x)=\frac{2\lambda p^2\alpha S_*^2}{15},\qquad
r=r_6(0)=\frac{2\lambda g k^2 Q^2 D^2p^2}{15}.
$$
The centre current changes by $\Delta J=-2r t^7/7+O(t^8)$. The sign of $\Delta R$ follows $g$. Using the opposite convention for $R$ without changing the Hamiltonian derivatives would reverse a sign in the feedback.

The first source for $\Delta f_{tt}$ is $-2g f_0\Delta R=gkQr\,t^8+O(t^9)$ at the centre, where $f_0$ is the driven control. The lower Taylor differences vanish throughout the neighbourhood, so spatial derivatives cannot advance the onset. The equation for $\Delta q_{tt}$ then supplies a further two integrations,
$$
\boxed{\begin{aligned}
\Delta f(t,0)&=\frac{gkQr}{9\cdot10}\,t^{10}+O(t^{11}),\\
\Delta q(t,0)&=-\frac{gk^2Qr}{9\cdot10\cdot11\cdot12}\,t^{12}+O(t^{13}).
\end{aligned}}
$$
The corresponding $\Delta\pi,\Delta s$ have the differentiated leading terms. For $Q>0$, nonzero $g,k$ and $p>0$, the displacement contrast is negative for either sign of $g,k$. If $q_{12}$ denotes the displayed coefficient, the oscillator energy contrast starts with $-11 w^2 Q q_{12}t^{12}$ for $w\ne0$.

### Cancellations in the central material sum and density

The order-six directional shifts cancel in the sum. For completeness, put $Z=e^{iCt}(U+V)/(2\sqrt D)$. The first surviving terms at zero are
$$
\Delta Z=\frac{i\lambda p z\,\alpha gD^3}{189}t^9+O(t^{10}),\qquad
\Delta\rho=-\frac{4\lambda p^2\alpha g D^4}{945}t^{10}+O(t^{11}).
$$
To check the extra orders, treat $A$ as the applied coefficient in the material equations. Through degree ten only its linear response can contribute to these contrasts. Two leading rotations can first enter at degree ten, where their direct effect is common, and the difference in $A$ from feedback starts at degree twelve. Reflection with the directions exchanged sends $A(x)$ to $-A(-x)$. Thus linear response to spatially even $A$ vanishes for the sum and density at zero. The first odd drive is the odd part of $A_6$, with $A_6'(0)=-2\alpha gD^2/3$.

For that part alone the preceding phase calculation gives $\mu_8=\lambda p S_* A_6^{\rm odd}/28$ at degree eight. Its opposite directional shifts vanish at zero. Transport of their spatial derivatives gives $\Delta Z=-i z\mu_8'(0)t^9/9$ to leading order. Similarly $r_8^{\rm odd}=\lambda p^2 S_*^2 A_6^{\rm odd}/14$. The two charge equations give $\Delta\rho(t,0)=(r_8^{\rm odd})'(0)t^{10}/45$ to leading order. With the earlier phase-rate convention $y=-\partial_t\arg(U+V)/C$, this yields $\Delta y=-\lambda p^2\alpha gD^3 t^8/(21C)+O(t^9)$.

## Identifiability and physical scope

* With known preparation scale and couplings, the local $q$ coefficient determines $p$ in ideal data. The normalized matter equations and all real-field equations depend on the weights only through $p$. Uniqueness makes $R,f,q$ and both canonical real-field momenta identical for conjugate phases at all common times. Even a complete record of the array cannot recover the sign of $h$. The complex directional sums can, but a physical measurement of those sums requires an additional phase-sensitive coupling. The specified array supplies no such coupling.
* The contrast requires $p,g,k,Q$ nonzero here. The twelfth-order signal is a **local** result inside an initially excited region. In a separate initially quiet region the real fields remain zero until their backward cone reaches a disturbance. A distant receiver needs propagation and a separate readout analysis. No finite noise tolerance or reliable detection at a chosen distance follows from this Taylor coefficient.
* A single autonomous array allows source and receiver regions through initial data. Preparing it, measuring it, supporting it mechanically and resetting it require physical specifications. Spatially fixed coupling masks would introduce momentum sources. For $w>0$ the bare quadratic potential is positive definite if $\Omega^2w^2>k^2$. At fixed matter state its effective $f^2$ coefficient after completing the square is $(\Omega^2+2gR-k^2/w^2)/2$. Conservation does not guarantee positivity or stability of the full Hamiltonian.

## Rotation as a limit

At fixed finite inputs the angle tends to zero as $t^5$. One singular family gives a finite rotation at a specified sampling time. Let $t=\varepsilon\tau$, $q(0,x)=\varepsilon^{-5/2}Q_*(x)$ with a fixed smooth profile, $F=\sqrt\varepsilon f$ and $Y=\varepsilon^{5/2}q$. Then
$$
F_{\tau\tau}=-kY+\varepsilon^2[F_{xx}-(\Omega^2+2gR)F],\qquad
Y_{\tau\tau}=-\varepsilon^2 w^2 Y-\varepsilon^4 kF .
$$
On a bounded scaled interval with uniformly regular rescaled solutions, $Y\to Q_*$ and $F\to-k Q_*\tau^2/2$. In the scaled matter equations the rotation rate is $gF^2$ and the remaining terms carry $\varepsilon$. Thus the leading map at $\tau=1$ is the real rotation with $b(x)=gk^2 Q_*^2(x)/20$. This construction fixes the sign of the accumulated angle and requires initial oscillator energy proportional to $\varepsilon^{-5}$ for $w>0$ and fixed profile. The rate is still active at the sampling time. A prescribed instantaneous rotation followed by free evolution would additionally require a controlled switch-off or escape of the drive. The closed equations and this limit alone do not provide it.
