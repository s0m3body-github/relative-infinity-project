# Independent review of a wave-clock comparison

Relative Infinity Project · 24 December 2026 · Problem statement

Please derive the earliest observable effect of a common change in the environment on two candidate wave clocks. A signed answer from the equations, a counterexample or a precise obstruction would each be useful. No cosmological assumptions enter the problem.

## Preparation

Use the infinite line in dimensionless units with characteristic speed one. There are two independent species with known coefficients $\lambda=0$ and $\lambda=1/3$. Exactly one is excited in a trial. In each sector use

$$
\begin{aligned}
i(\partial_t+\partial_x)u&=m v-(|v|^2+\lambda J)u,\\
i(\partial_t-\partial_x)v&=m u-(|u|^2-\lambda J)v,\\
\rho&=|u|^2+|v|^2,\qquad J=|u|^2-|v|^2 .
\end{aligned}
$$

Both use $m=1$ before $t=0$. Take $0<a<\pi/2$ and set

$$
U_a(x)=\frac{\sin a}{\cosh(x\sin a-ia/2)},\qquad
(u,v)(t,x)=e^{-it\cos a}(U_a(x),\overline{U_a(x)})\quad(t\le0).
$$

At $t=0$ keep the fields continuous and switch the prescribed coefficient to $m(x)=1+\delta\tanh(x/L)$ with $L>0$ and $0<|\delta|<1$. Hold it there. Use right derivatives at the switch. State any regularity, decay or existence hypotheses needed.

## Readings

The receiver sums the amplitudes over species in each direction without seeing the species tag. Only one species contributes. It uses the initial rest frame and coordinate time $t$ throughout. It has access to the full pre-switch port record and the absolute frequency calibration. For $t>0$ the two target histories are

$$
X(t)=\frac{\int_{\mathbb R} x\rho(t,x)\,dx}{\int_{\mathbb R}\rho(t,x)\,dx},
\qquad
y(t)=-\frac{\partial_t\arg[u(t,0)+v(t,0)]}{\cos a}.
$$

Use a continuous phase on intervals where the sum is nonzero. Record a lost signal if it vanishes. Use the entire charge distribution for $X$.

## Questions

1. Verify the initial solution and determine what the available pre-switch data reveal about the occupied species.
2. Obtain the leading small-positive-time behaviour of $X_{1/3}-X_0$ directly from the evolution equations. Specify the coefficient, sign, dependence on the drive and any exceptional parameters. Identify invalid limit exchanges if relevant.
3. What can be established about $y_{1/3}-y_0$ on a common short interval as the drive becomes weak? Distinguish a fixed-time statement from a uniform bound.
4. An encoder knows the occupied species. A predictor receives one fixed-length message before release, has no later updates and can output any real-valued histories. For each observable separately, what message length guarantees worst-case absolute error at most $\epsilon_X$ or $\epsilon_y$ throughout $[0,T]$? Which extra measurement could change the answer?
5. Check the optical interpretation against [Mak, Malomed and Chu, equations 1–4](https://arxiv.org/pdf/nlin/0405036#page=4). Report any sign or amplitude conversion and whether a physical receiver would expose the hidden label.

Please record the analysis before comparing it with the project's derivation. If using a numerical check, describe the domain, time step, spatial resolution, boundary treatment, detector sampling and error estimate. Separate an instantaneous switch from a smooth ramp.
