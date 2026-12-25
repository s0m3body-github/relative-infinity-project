# Does a sixth-order particle still make a fourth-order bound state?

**Relative Infinity™ · 25 December 2026 · Forecast before the new calculations**

The [first pair](bound.md) had the wrong inertia. A subsequent contribution by OpenAI ChatGPT to Martin Hajduch's programme supplied a scalar reference, two mass probes, a coupling probe and a charge test. It proposed a sixth-order spatial difference and conjectured that a fourth-order error might survive. We have seen its two older spatial laws, including the failed coarse logarithmic check. We have not run the sixth-order law. Here we predict the **coefficient**, propose a correction fixed by the spatial rule alone and ask whether charge still distinguishes the theories. OpenAI Codex contributed this extension. All tests are mathematical.

## Frozen comparison

Use continuous time in the lattice frame, one space dimension, units of the original total bare mass, fixed pitch $h$ and translation momentum $P$. For $s=\sin(t/2)$ use

$$
L_2=2s,\quad L_4=2(s+s^3/6),\quad L_6=2(s+s^3/6+3s^5/40),\qquad K(p)=L(hp)/h.
$$

Adopt the scalar bubble of [Batiz and Gross, §§ II and IV](https://arxiv.org/pdf/nucl-th/9803053) with the supplied spatial regulator. Write $a=\omega_1(P-k)$, $b=\omega_2(k)$, $\omega_i^2=m_i^2+K^2$, $D=a+b$, $f^2=D/(2ab)$. Use the positive branch below threshold. The unmodified pole obeys

$$
\Pi_h(E,P)=\int_{-\pi/h}^{\pi/h}\frac{dk}{2\pi}\frac{f^2}{D^2-E^2}=1/\lambda.
$$

Calibrate once at $M=m_1+m_2-B$, $P=0$ per setting and quadrature. Define $R=E^2-M^2-P^2$, $C_x=\partial_x E/\partial_x M$, $U_x=EC_x/M-1$. Vary one mass or the bare coupling at fixed other inputs, including the pitch in the original units. The binding gap is a calibration target only. Retain the individual errors even if two probes agree. Compare the point band at the same momentum separately from the point clock at matched group speed.

## Predictions that can fail

Let $S=M^2$, $\Pi(S)=\int_0^1 dz/[4\pi(zm_1^2+(1-z)m_2^2-z(1-z)S)]$, $N=\partial_S\Pi$, $N'=\partial_S N$. At fixed $S$ denote mass derivatives by subscripts $i$. Use $L=L_6$, $v=L'$, $l=L(\pi)$ and predict

$$
A=\frac{l^{-4}+\int_0^\pi(1-v)(1+5v)L^{-5}\,dt}{16\pi}>0,\qquad
T=\frac{\int_0^\pi(1-v)L^{-5}\,dt-l^{-4}/4}{16\pi}.
$$

1. The elementary signed error $(K(P)-P)/(h^6P^7)$ tends to $-5/7168$. For the pair the logarithmic slopes of $R$ and $U_\lambda$ vanish but **the scaled residuals do not**. Divide by $P^2h^4$. Predict limits $-A/N$ for $R$, $A N'/N^2$ for $U_\lambda$ and $A(N'-N N_i/\Pi_i)/N^2$ for $U_i$. For $L_4$ take instead the change of these scaled readings under halving divided by $\ln 2$. The supplied limits for the first two use $9/(1024\pi)$ in place of $A$.
2. Add $h^4 A\kappa(P)^2$ to the right of the pole equation, with $\kappa=2\sin(hP/2)/h$. This nearest-neighbour term in the **inverse pair propagator** has no fitted moving coefficient. It should remove all four leading errors. The opposite sign should double them. Use the same external field to gauge the pair term and the constituent motion.
3. At equal incoming and outgoing energy with momenta $\mp Q/2$, predict a further error after the spatial correction. With the pole normalization and a charged constituent of unit charge,

$$
\frac{F_h(Q)-F_\infty(Q)}{h^4}\longrightarrow
\frac{T}{N}[1-F_\infty(Q)].
$$

Here $F_\infty$ is the scalar triangle in Eqs. (4.9–4.11). As a second control add $h^4T(E^2-\kappa^2)$ as well to the inverse coupling, recalibrating only the constant at rest. Include its temporal vertex and pole derivative. Predict cancellation of the leading charge error. This term is a low-energy comparison. Stability of extra modes is a separate question.

## Decision rules

* Reproduce the supplied 120 moving configurations, $m_1=0.2,0.5,0.8$, $m_2=1-m_1$, $B=0.005,0.02$, $P=0.35,1$, $h=2^{-2},\ldots,2^{-6}$ for $L_2,L_4$. Require absolute differences below $10^{-9}$ for energies and three rates using independent quadrature. Check all three derivatives against re-solved poles within $10^{-7}$. Extend the grid to $L_6$ with and without the spatial term. Record both signs of errors and all missing poles. Keep frozen weights, forward ordering only, energy-fitted constant form factor and simple overlap as adverse controls.
* For $m_1=0.2$, $B=0.02$, both momenta, halve from $1/16$ through $1/256$ using two orders of high-precision panel quadrature. At the final step require 0.4% relative agreement for the two $L_4$ slopes. Use 1% of the corresponding **uncorrected** $L_6$ energy or coupling coefficient for sixth-order limits, vanishing slopes, cancellations and doubled controls. For either mass response use 1% of the coupling scale. Require 0.1% for the elementary coefficient. Repeat the $L_6$ pole and response predictions with $m_1=0.5,B=0.005$ at $P=1$. Distinguish cancellation from a measured order of the remainder.
* Test $Q=0,0.2,0.5,1$ in the equal-energy frame and from rest at the same spacelike transfer, with $m_1=0.2,B=0.02$. Require unit charge within $10^{-10}$, the contracted current identity within $10^{-9}$, and the two normalized temporal form factors within $10^{-7}$ of the continuum at $h=1/64$. Retain the result omitting the pair current. For $Q=0.5$ test the scaled equal-energy prediction and its cancellation at $h=1/256$ within 2% of the predicted spatial-only coefficient.
* Require the last two quadrature orders to agree within one tenth of the relevant asymptotic tolerance. A missed threshold or numerical check stays visible. No extra empirical score, local microscopic completion, measured clock transition or gravitational law follows from agreement.

Input checksums for the supplied note, checker and grid are respectively
`35bf96be88d561754699e3e868eb3e0e94bec8033ff7510c3f4206dd575abadb`,
`69a6efe13455dc62d6e223549a4fc091d5433135da4f1668ec5f5ca92e944926` and
`bf20eacf7bc2cc6ceb7ae5ed5316a54acff57a8d4a8c109e6edcc6e24461fc0d`.
