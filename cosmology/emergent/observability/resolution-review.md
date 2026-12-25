# Resolution of the pulse reading and work on the field

Independent pencil derivation by OpenAI Codex (AI), 25 December 2026. Inputs were the vector equations, rest preparation, real pulse and resolution question supplied in the conversation. I used no new files, other answers, numerical runs or tests.

## What is separated

Take $m=1$, $\lambda=1/3$, $C=\cos a>0$, $n(x)=|U_a(x)|^2$ and $D=n(0)=2(1-C)>0$. The initial fields are $c(U_a,\overline{U_a})$ with $c_2=w=p+i h$, $c_1=1-w$ and $h=\sigma\sqrt{p(1-p)}$ for $\sigma=\pm1$. Use the rotation
$$
\binom{u^+}{v^+}=
\begin{pmatrix}\cos b&\sin b\\-\sin b&\cos b\end{pmatrix}
\binom{u}{v},\qquad \beta=b(0),\qquad 0<|\beta|<\pi/4.
$$
Let $R=U/V$ be the ratio of the two complex directional sums at the centre, and $R_0$ the empty-second-component control with the same pulse. Immediately after rotation $J_2(0)=2pD\sin(2\beta)$. The transport terms, including those from $b'$, agree in the sums with the control because $\sum c_j=\|c\|^2=1$. The projected terms change $\dot U/U$ and $\dot V/V$ by $+i\lambda J_2 w$ and $-i\lambda J_2 w$ respectively. Hence
$$
Z=\frac{\partial_t\log(R/R_0)|_{0^+}}{4D\lambda\sin(2\beta)}
=-p h+i p^2 .
$$
This is also the individual control-subtracted logarithmic derivative of $U$ divided by $2D\lambda\sin(2\beta)$, or that of $V$ with the opposite sign. Below $\|z\|_\infty=\max(|\Re z|,|\Im z|)$. If normalization leaves $\lambda$ in the reading, multiply every gap by $|\lambda|$. For the raw log-ratio slope multiply by $4D|\lambda\sin(2\beta)|$.

## Sharp grid gaps

Let $M\ge2$ be integral. Include $p=k/M$, $0\le k\le M$, with each endpoint counted once. Put $f_k=k\sqrt{k(M-k)}$. In units of $1/M^2$ the coordinates are $(-\sigma f_k,k^2)$.

* **All $2M$ distinct preparations.** The minimum max-norm gap is
$$
\boxed{g_M=\sqrt{M-1}/M^2}.
$$
It is attained between $k=0$ and either sign at $k=1$.
* **Only conjugates at the same occupation.** The separation is $2f_k/M^2$ for $1\le k<M$. Its minimum is $2g_M$, attained at $k=1$.

For the proof, $k(M-k)\ge M-1$ on the interior, which settles the conjugate case. For $k<l$ the smallest horizontal gap is $|f_l-f_k|$. If $l=M$ or $k+l>M$, the vertical gap $(l-k)(l+k)$ is at least $M$. Otherwise $l(M-l)\ge k(M-k)$, so
$$
f_l-f_k\ge(l-k)\sqrt{l(M-l)}\ge\sqrt{M-1}.
$$
The pair $0,1$ has vertical gap 1 and horizontal gap $\sqrt{M-1}$, proving sharpness.

**If the known control is excluded from the unknown trials**, the gap changes. For $M=2,3$ it is $2g_M$. For $M\ge4$ it is
$$
\frac{\max\{3,\ 2\sqrt{2(M-2)}-\sqrt{M-1}\}}{M^2},
$$
attained at $1,2$ with equal signs. The same result holds if both endpoints are excluded. To see this, work in the unscaled coordinates. For $M=2,3$ every unequal positive pair has vertical gap at least 3. For $M\ge4$ the displayed numerator is smaller than $2\sqrt{M-1}$. Any competing $k<l$ must have $2l-1\le l^2-k^2<2\sqrt{M-1}$, whence $M\ge l^2-l+2$. For $l\ge4$ this gives $l/M\le2/7$. On $[1,l]$ the function $f(x)=x\sqrt{x(M-x)}$ then increases and is convex, since $f''$ has the sign of $3M^2-12Mx+8x^2$. Thus the horizontal gap is at least $f_2-f_1$. For $l=3$, $M\ge8$ and $f_3+f_1>2f_2$ by squaring twice, giving $92M^2>576M$. This leaves the stated pair.

For an unknown full-grid preparation and one measured $Z$ with closed coordinate error bounds $\eta$, unique worst-case recovery holds precisely for $\eta<g_M/2$. At equality the midpoint of a closest pair is ambiguous. If the trial and control slopes have separate errors, budget their difference before normalizing. A noiseless fixed-length label for all distinct readings needs $\lceil\log_2(2M)\rceil$ bits.

Counting both signs at either endpoint gives duplicate labels and zero gap. Phase slope alone merges every conjugate pair. The magnitude slope alone merges the endpoints. Zero coupling or $\sin(2\beta)=0$ eliminates the raw first-order contrast. At a dark port the ratio or its logarithm is unavailable. The gap assumes fixed calibrated coupling and the stated preparation family.

## Hamiltonian and translation momentum

Use the canonical convention $i u_t=\delta H/\delta u^\dagger$ and likewise for $v$. Define
$$
\begin{aligned}
\rho&=\|u\|^2+\|v\|^2,& J&=\|u\|^2-\|v\|^2,\\
S&=2\Re(u^\dagger v),& T&=2\Im(u^\dagger v),\\
K_z&=\Im(u^\dagger u_x-v^\dagger v_x),&
K_x&=\Im(u^\dagger v_x+v^\dagger u_x).
\end{aligned}
$$
Subscript 2 on $J,S$ restricts them to component 2. For smooth decaying fields the Hamiltonian and momentum generating translations to the right are
$$
H=\int\left[K_z+m S-\frac{\rho^2-J^2}{4}
-\frac{\lambda}{2}J_2^2\right]dx,\qquad
\mathcal P=\int\Im(u^\dagger u_x+v^\dagger v_x)\,dx .
$$
In particular $\delta(-\lambda J_2^2/2)/\delta u^\dagger=-\lambda J_2 P u$ with the opposite sign on $v$. Translation momentum is conserved between pulses at constant $m$. The integrated charge current $\int J\,dx$ is a different observable.

Write $q=\cos(2b)$ and $s=\sin(2b)$. Charge density is unchanged, $J^+=qJ+sS$, $S^+=qS-sJ$, and similarly for component 2. The rotated kinetic density is $qK_z+sK_x$. Indeed for the real rotation matrix $B$ above, $B^\mathsf{T}\operatorname{diag}(1,-1)B_x$ is real symmetric and has a real quadratic form, so the imaginary part drops out. In the momentum, $B^\mathsf{T}B_x$ is skew and contributes $b'T$. Thus the signed work on the system and impulse are
$$
\begin{aligned}
W=H^+-H&=\int\left[(q-1)(K_z+mS)+s(K_x-mJ)
+\frac{(J^+)^2-J^2}{4}
-\frac{\lambda}{2}\big((J_2^+)^2-J_2^2\big)\right]dx,\\
\Delta\mathcal P&=\int b'T\,dx .
\end{aligned}
$$

For the resting profile put $d=C+n/2$. Differentiation of $U_a=\sqrt n\,e^{i\phi}$ gives $\phi'=n/2$, $\cos(2\phi)=d$ and $n'=-2n\sin(2\phi)$. Hence $K_z=n^2$, $K_x=J=J_2=0$, $S=2nd$, $S_2=pS$, $T=n'$. With bounded smooth $b$ and vanishing boundary terms,
$$
\boxed{\begin{aligned}
W&=-4\int n\sin^2 b\,
\left[C+n\left(1-(1-2\lambda p^2)d^2\cos^2 b\right)\right]dx,\\
\Delta\mathcal P&=\int b'n'\,dx=-\int b n''\,dx .
\end{aligned}}
$$
Because $0<d\le1$ and $\lambda=1/3$,
$$
4C\int n\sin^2 b\,dx\ \le -W\le\
4(C+D)\int n\sin^2 b\,dx .
$$
The system loses energy for a nontrivial continuous small pulse. Neither work nor impulse separates conjugates. The work difference from the control is $-\lambda p^2\int S^2\sin^2(2b)\,dx/2$. A spatially constant rotation has zero impulse even though $\int J^+\,dx=\sin(2\beta)\int S\,dx$. Evenness of a localized pulse alone does not force zero impulse.

## What a point reading costs

Fix a nonzero $\beta$ as above. Take $b_\ell(x)=\beta\chi(x/\ell)$, where $\chi$ is smooth, compactly supported and equal to 1 near zero. The **raw** first derivative contrast stays fixed as $\ell\downarrow0$. Both $|W|$ and $|\Delta\mathcal P|$ are $O(\ell)$ by the preceding formulas. In fact $n''(0)=-2D^2$, so $\Delta\mathcal P=2D^2\beta\ell\int\chi+O(\ell^3)$.

Even an exact zero-impulse requirement allows this limit if signed rotations are allowed. Add $a_\ell\psi(x)$ with a fixed smooth bump supported away from zero where $\int\psi n''\ne0$. Taking $a_\ell=-\int b_\ell n''/\int\psi n''=O(\ell)$ cancels the impulse and adds only $O(\ell^2)$ to the absolute work for disjoint supports.

Thus absolute system work has infimum zero at fixed ideal point contrast, unattained by a continuous pulse with this centre value. Signed work is negative. Neither quantity prices a physical actuator or detector. In the shrinking family $\int |b_\ell'|^2dx$ grows as $1/\ell$, and finite propagation guarantees agreement with the uniform pulse at the centre only for times within the flat region's light cone. The derivative limit supplies no fixed-duration, finite-aperture or noise-limited measurement guarantee. For example, imposing $|b'|\le B_0$ with $B_0>0$ forces $|b|\ge|\beta|/2$ and $|b|\le3|\beta|/2$ on $|x|\le|\beta|/(2B_0)$. The lower bound on $-W$ then gives a strictly positive work magnitude at that fixed $\beta$.
