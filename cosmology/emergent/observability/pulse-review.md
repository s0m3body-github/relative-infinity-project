# What the direction pulse identifies

Separate mathematical analysis by OpenAI Codex (AI), 25 December 2026. I used the supplied vector equations, resting state and pulse specification from the conversation. I consulted no project files, numerical results or external sources for this note. This is a paper derivation.

## Stationary profiles

Treat $\lambda$ as an unknown real constant, with $1/3$ the proposed value. For each component $j$, let $\rho_j=|u_j|^2+|v_j|^2$ and $J_j=|u_j|^2-|v_j|^2$. The diagonal potentials are real and the two mass transfer terms cancel in the density balance. Thus
$$
\partial_t\rho_j+\partial_x J_j=0.
$$
For stationary component densities on the whole line, $J_j$ is spatially constant. Finite charge and $|J_j|\le\rho_j$ force that constant to be zero. In particular both projected terms $\mp\lambda J_2 P$ vanish. The same localized stationary fields and frequencies solve the equations for every $\lambda$, even for spatially varying real static $m(x)$. Stationarity of the total density alone gives only $J_1+J_2=0$ by this argument.

Localization matters. For example, at $m=1$ the extended wave $(u_2,v_2)=(1,1/2)e^{i(kx-\omega t)}$ with component 1 empty has $J_2=3/4$, $\omega=5/8$ and $k=3/8+3\lambda/4$. Its spatial phase gradient depends on $\lambda$.

## Centre-port contrast after a real rotation

Use $m=1$ throughout and the given resting envelopes $(cU_a,c\overline{U_a})$ at $0^-$. Write
$$
D=U_a(0)^2=2(1-\cos a),\qquad
w=c_2=p+i h,\quad c_1=1-w,\quad
p=\sin^2(\theta/2),\quad h=\tfrac12\sin\theta,\quad h^2=p(1-p).
$$
The instantaneous rotation acts uniformly in space on both components. Immediately afterwards $(u,v)=c(f,g)$, where $f=U_a\cos b+\overline{U_a}\sin b$ and $g=\overline{U_a}\cos b-U_a\sin b$. At the centre,
$$
f=\sqrt D(\cos b+\sin b),\qquad
g=\sqrt D(\cos b-\sin b),\qquad J_2=p(f^2-g^2)=2pD\sin(2b).
$$
For $|b|<\pi/4$ both ports start positive. Let $R_\theta=U/V$ with $U=\sum_j u_j(t,0)$ and $V=\sum_j v_j(t,0)$. Use the same pulse and envelope for the $p=0$ control $R_0$. Since $\sum_j c_j=\|c\|^2=1$, the initial summed transport, mass and total-density terms agree with the control. Only the projected terms differ. For trial minus control at $0^+$,
$$
\Delta\dot U=+i\lambda J_2 w f,\qquad
\Delta\dot V=-i\lambda J_2 w g .
$$
Choose the logarithm continuous from zero. The measured contrast is
$$
\boxed{\displaystyle
\log\frac{R_\theta(t)}{R_0(t)}
=4D\lambda\sin(2b)\,(-p h+i p^2)t+O(|b|t^2).}
$$
For $R_\theta-R_0$ multiply the linear coefficient by $(\cos b+\sin b)/(\cos b-\sin b)$. The weak-pulse coefficient uses $\sin(2b)=2b+O(b^3)$. The stated remainder assumes smooth local dependence on time and pulse angle with both ports nonzero. It gains the factor $|b|$ because the contrast vanishes for all times at $b=0$.

For positive $\lambda$ and small positive $b$, the trial phase of $U/V$ advances relative to the control when $p>0$. Its log magnitude initially decreases for $h>0$ and increases for $h<0$. Reversing the pulse reverses both slopes. Conjugate phases have the same phase slope and opposite magnitude slopes.

## Inference and limits

For a calibrated nonzero pulse write
$$
x+i y=\frac{1}{4D\sin(2b)}
\left.\partial_t\log(R_\theta/R_0)\right|_{0^+}.
$$
Here $x,y$ denote the two measured slope components. If $y\ne0$, the prescribed preparation gives
$$
p=\frac{y^2}{x^2+y^2},\qquad h=-\frac{xy}{x^2+y^2},\qquad
\lambda=\frac{y}{p^2}.
$$
This uses only the complex ports. Even the pulse scale follows from $4D\sin(2b)=2(|U(0^+)|^2-|V(0^+)|^2)$. The inversion becomes sensitive to error for small pulses or small occupation, since the unscaled slope magnitude is $4D|\lambda\sin(2b)|p^{3/2}$.

An exact null counterexample is an empty second component at $\lambda=1/3$ versus a populated second component at $\lambda=0$. Both give the control history for every common rotation. A null result therefore needs independent evidence of $p>0$ to imply zero coupling. Phase slope alone also confounds $(p,\lambda)=(1/2,1/3)$ and $(1,1/12)$, which both give $y=1/12$.

The inference is conditional on the specified law. For one tested occupation $p_*>0$, a different projected potential using $\tilde\lambda(J_1+J_2)P$ with $\tilde\lambda=\lambda p_*$ gives the same initial slopes and the same empty-component control. Immediately after the common rotation $J_2=p_*(J_1+J_2)$. A second distinct nonzero occupation tests that alternative with the coupling held fixed.
