# Photon stress from the Maxwell tensor

[Study](README.md) · [Action and matching](action.md) · [Earlier trace derivation](../coulomb.md) · [Direct quadrature](electric.py) · [Numerical record](runs.md)

**One inverse power of $\nu$ follows from the electric tensor before adding matter.** This fixes the expression for the stated model, state normalization and contact subtraction. The [preprint, Eq. 33](https://arxiv.org/pdf/2412.09664#page=6) prints two powers outside the bracket. We retain that expression as a distinct test. There is no author confirmation of a correction here.

## Observable and subtraction

Use the leading Coulomb singlet of two distinguishable point Dirac fields. In the static Breit frame write $M=m_1+m_2$, $\mu=m_1m_2/M$, $c_i=\mu/m_i$, $\beta=\mu/M=c_1c_2$, $\kappa=\mu\alpha$ and $z=Q/\kappa>0$. Use $\mathbf q=z\hat{\mathbf e}_3$ for the **dimensionless** spatial transfer and divide the spatial stress matrix element by the state normalization and by $\mu\alpha^2$. Call the 33 component $L$ and either transverse diagonal component $T$. For any part of the tensor, even one exchanging force with another part,

$$
d=\beta D=\frac{4(L-T)}{z^2}.
$$

An isotropic term cancels in this difference. Conservation of the total tensor further requires $L_{\rm total}=0$. The two tests are independent. In particular $L_\gamma=-M\bar c_\gamma/(\mu\alpha^2)$ in [Freese's notation, Eqs. 31–35](https://arxiv.org/pdf/2412.09664#page=6).

The normalized relative density is $e^{-2x}/\pi$ with $x=\kappa r$. Its transform is $F(k)=16/(4+k^2)^2$. Define

$$
 \tau_i=(c_i z/2)^2,\quad f_i=(1+\tau_i)^{-1},\quad F_i=f_i^2,\quad
 h_i=\frac{1-\arctan\sqrt{\tau_i}/\sqrt{\tau_i}}{\tau_i}.
$$

Start with $T^{ij}_\gamma=\delta_{ij}\mathbf E^2/2-E_iE_j$. For one point self field subtract the zero-transfer contact **about that charge**, then translate and average. In dimensionless coordinates the finite integral about the charge is

$$
 \int_0^\infty\frac{dr}{r^2}\int\frac{d\Omega}{4\pi}
 \left(\frac{\delta_{ij}}2-n_i n_j\right)[\cos(zru)-1],
 \qquad u=n_3 .
$$

The radial integral is $-\pi z|u|/2$. Azimuthal averaging gives the angular factors $1/2-u^2$ and $u^2/2$. Hence the two self fields give

$$
 L_{\rm self}=0,\qquad T_{\rm self}=-\frac{\pi z}{16}(F_1+F_2).
$$

This subtraction removes the point divergence and retains the finite, nonlocal field. Dropping the entire self contribution leaves $L$ unchanged.

## Interference of the fields

A Fourier mode of the electric field of a point charge at $\mathbf r_i$ is proportional to $-i e_i\mathbf k\, e^{-i\mathbf k\cdot\mathbf r_i}/k^2$. Convolve two modes, use opposite charges and average the two orderings with the relative density. With $c=c_1$ or $c_2$ (interchanged by $\mathbf k\mapsto\mathbf q-\mathbf k$), set

$$
 A=k^2,\quad B=|\mathbf q-\mathbf k|^2,\quad
 C=|\mathbf k-c\mathbf q|^2+s^2,\qquad
 \int_* =4\pi\int\frac{d^3k}{(2\pi)^3}.
$$

The cross stress is

$$
 -2\int_*\frac{N_{ij}}{AB}\frac{16}{C^2}\bigg|_{s=2},\qquad
 N_{ij}= k_{(i}(q-k)_{j)}-\frac{\delta_{ij}}2\mathbf k\cdot(\mathbf q-\mathbf k).
$$

The parentheses include the factor $1/2$. After averaging about the axis, $N_L=[k_3(z-k_3)+k_\perp^2]/2$ and $N_T=-k_3(z-k_3)/2$. Two polynomial identities separate the integrals,

$$
 \frac{N_L}{AB}=\frac1{2z}\left(\frac{k_3}{A}+\frac{z-k_3}{B}\right),\qquad
 N_L-N_T=\frac32 N_L-\frac{A+B-z^2}{8}.
$$

For $\ell=cz$, a single Feynman parameter gives

$$
 J(\ell,s)=\int_*\frac1{AC}
 =\frac12\int_0^1\frac{du}{\sqrt{u[s^2+(1-u)\ell^2]}}
 =\frac{\arctan(\ell/s)}{\ell}.
$$

Differentiating at fixed $\ell$ or fixed $s$ gives

$$
 \int_*\frac1{AC^2}=-\partial_{s^2}J=\frac1{2s(s^2+\ell^2)},\qquad
 \int_*\frac{k_3}{AC^2}=-\ell\partial_{s^2}J+\tfrac12\partial_\ell J
 =\frac{1-(s/\ell)\arctan(\ell/s)}{2s\ell}.
$$

Reflection supplies the integrals with $B$. Substitution at $s=2$ yields

$$
 L_\gamma=-\sum_i c_i h_i,\qquad
 d_{\rm cross}=\frac{6L_\gamma+f_1+f_2}{z^2}-\mathcal T_2,\qquad
 \mathcal T_2=16\int_*\frac1{ABC^2}\bigg|_{s=2}.
$$

## The disputed power

Put $t=s^2-\beta z^2$, $\nu_s=t/(sz)$. Since $C=(1-c)A+cB+t$, multiplication by $t$ reduces the triangle $J_3=\int_*1/(ABC)$ to three two-denominator integrals. The massless one is $J(z,0)=\pi/(2z)$. Thus

$$
 ztJ_3=\frac\pi2-\arctan(cz/s)-\arctan((1-c)z/s)=\arctan\nu_s .
$$

The middle expression lies in $(-\pi/2,\pi/2)$ and passes through zero. No branch jump occurs. Differentiate **before** setting $s=2$,

$$
 \mathcal T_2=-16\partial_{s^2}J_3\big|_{s=2}
 =\frac{16}{z}\left[\frac{\arctan\nu_s}{t^2}
 -\frac{s^2+\beta z^2}{2s^3 zt(1+\nu_s^2)}\right]_{s=2}.
$$

For $t=0$, expand $J_3=1/(sz^2)-t^2/(3s^3z^4)+O(t^4)$ first. This gives $\mathcal T_2=1/z^2$ at $s=2$. For the general case use $(s^2+c_1^2z^2)(s^2+c_2^2z^2)=t^2+s^2z^2$ to combine the rational terms. With $\nu=\nu_2=(4-\beta z^2)/(2z)$,

$$
 \frac{f_1+f_2}{z^2}-\mathcal T_2
 =\frac4{z^3\nu}-\frac{4\arctan\nu}{z^3\nu^2}.
$$

Adding the self fields gives the desired photon form factor,

$$
 \boxed{\displaystyle
 \beta D_\gamma=\frac{\pi}{4z}\sum_i F_i+
 \frac4{z^3\nu}\left(1-\frac{\arctan\nu}{\nu}\right)
 -\frac6{z^2}\sum_i c_i h_i .}
$$

At $\nu=0$ the middle term is $4\nu/(3z^3)+O(\nu^3/z^3)$. It changes sign. The printed alternative instead tends to $4/(3z^3)$. The two agree at $\nu=1$, so a check there alone cannot discriminate.

## Independent matter and limit checks

The leading Dirac momentum flux for a real wave is $(\partial_i\psi\,\partial_j\psi-\psi\partial_i\partial_j\psi)/(2m)$ for each constituent. For $\psi\propto e^{-x}$ the angular tensor is proportional to $\delta_{ij}-n_i n_j$. The radial integral $4\int_0^\infty x e^{-2x}\cos(c_i z u x)\,dx$ equals $I_i=(1-\tau_i u^2)/(1+\tau_i u^2)^2$. Thus

$$
 L_i=\frac{c_i}{2}\int_0^1(1-u^2)I_i\,du=c_i h_i,\qquad
 T_i=\frac{c_i}{4}\int_0^1(1+u^2)I_i\,du=\frac{c_i}2(f_i-h_i).
$$

Consequently $L_{\rm total}=0$ at every transfer. Matter alone has $L(0)=1/3$. The expansion at small positive $z$ is

$$
 d_\gamma=\frac45-\frac{2\beta}5-\frac{\pi z}{8}+O(z^2),\quad
 d_{\rm matter}=\frac{1-3\beta}{5}+O(z^2),\quad
 D(0)=M/\mu-1 .
$$

These give the [photon and total forward values in Eqs. 36 and 41](https://arxiv.org/pdf/2412.09664#page=6). Omitting the finite self fields leaves $d\sim-\pi/(2z)$. The printed alternative leaves $d\sim-2/z^2$. The linear term in $|Q|$ is nonanalytic in $Q^2$.

There is a further check away from the origin. Take the second mass to infinity at fixed $z$ and put $\tau=z^2/4$. Then $(c_1,c_2)\to(1,0)$ and $\nu\to1/\sqrt{\tau}$. Using $\arctan(1/x)=\pi/2-\arctan x$ for $x>0$, the total in the paper's heavy-source normalization becomes

$$
 \lim\frac{m_1}{4M}D=\frac18\left[
 \frac1{1+\tau}+\frac{\arctan\sqrt{\tau}}{\sqrt{\tau}}-
 \frac{\pi\sqrt{\tau}(\tau+2)}{4(1+\tau)^2}\right].
$$

This reproduces [Eq. 40](https://arxiv.org/pdf/2412.09664#page=6) as a function of transfer. The extra inverse power would multiply just the middle **photon** contribution by $\sqrt{\tau}$ before combination.

## How the integration avoids assuming the answer

For the cross term the [quadrature](electric.py) uses the raw $N_L,N_T$ in prolate coordinates $|\mathbf k|=z(\lambda+v)/2$, $|\mathbf k-\mathbf q|=z(\lambda-v)/2$, $\lambda\ge1$, $|v|\le1$. Then

$$
 k_3=\frac z2(1+\lambda v),\quad k_\perp^2=\frac{z^2}4(\lambda^2-1)(1-v^2),\quad
 \frac{4\pi\,d^3k}{(2\pi)^3 AB}\ \longrightarrow\
 \frac{2\,d\lambda\,dv}{\pi z(\lambda^2-v^2)} .
$$

For each sign of $v$, map $(1-1/\lambda,1-|v|)$ to $(r,ry)$ and $(ry,r)$ on two unit-square triangles. Their Jacobian $r$ cancels the corner singularity. Independent one-dimensional quadratures supply the angular self and matter components. The numerical projection uses neither the triangle reduction nor the potential-square identity of the earlier trace calculation.
