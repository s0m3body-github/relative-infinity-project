# Physical Observability and Predictive Information

**Prospective protocol 1 · 24 December 2026 · Relative Infinity Project**

This is a prediction before the first numerical test. It is open to refutation. OpenAI Codex contributed to the proposed derivation and design. Independent assessment is pending. A mathematical experiment on prescribed fields makes no claim about a new gravitational law or an existing optical apparatus.

## Which observation can uncover a hidden interaction?

A known apparatus has two independent species. Exactly one is excited. Its label is withheld. The right and left receiver ports each sum the corresponding complex amplitudes over species with equal gains. No power scale, trigger, file name, hardware identifier or other channel may encode the label. Compare also a receiver given the label. Equivalently a single occupied channel may have one of two unknown constitutive laws. Those interpretations have the same records here. Only the former assumes one known pair of equations and unknown occupancy. Neither demonstrates hidden initial phase in one scalar equation.

For each species on the line, in common dimensionless units with characteristic speed one, take

$$
\begin{aligned}
i(\partial_t+\partial_x)u&=mv-(|v|^2+\lambda J)u,\\
i(\partial_t-\partial_x)v&=mu-(|u|^2-\lambda J)v,\\
\rho&=|u|^2+|v|^2,\qquad J=|u|^2-|v|^2 .
\end{aligned}
$$

The choices are $\lambda=0$ (massive Thirring) and $1/3$ (Kerr coupled modes). For [Mak, Malomed and Chu, equations 1–4](https://arxiv.org/pdf/nlin/0405036#page=4), the latter uses $u=\sqrt{3/2}\,U$, $v=-\sqrt{3/2}\,V$ and $m=\kappa$. A physical comparison requires independent calibration of this conversion. Before release set $m=1$ and

$$
(u,v)=e^{-it\cos a}(W,\bar W),\qquad
W=\frac{\sin a}{\cosh(x\sin a-ia/2)},\qquad Q=\int\rho\,dx=4a .
$$

At zero keep the fields continuous and switch to $m=1+\delta f(x)$, $f=\tanh(x/L)$. Use the initial rest frame, the same coordinate time, fixed tap at zero and the whole charge centre

$$
y=-\frac{\partial_t\arg(u+v)(t,0)}{\cos a},\qquad
X=Q^{-1}\int x\rho\,dx .
$$

Retain absolute rates and signed values. The rate uses the evolving field equations or an independently converged phase derivative. Record a lost tap if the central sum vanishes. Flag a sampled amplitude below a tenth of its initial magnitude.

## Predictions to challenge

Let differences be Kerr minus Thirring. Both complex profiles, intensity and raw frequency $\cos a$ should coincide before release. Both initial accelerations should equal $-\delta\int f'\rho_0\,dx/Q$. With $r_0=\operatorname{Re}(\bar u v)$ at release, the proposed short-time prediction is

$$
\Delta X=Ct^4+o(t^4),\qquad C=-\frac{\lambda\delta}{3Q}\int f\rho'_0 r_0\,dx,\quad \lambda=1/3.
$$

I predict $C>0$ for positive drive, both individual centres initially moving to the left, and exact reversal of displacement on changing the sign. Clock rates should be even in the drive and their difference at most quadratic in drive magnitude in the weak limit on a fixed short readable interval. The clock claim concerns the rate. An integrated count is a separate observable.

* **Primary test.** Fix $a=0.85$, $L=2$, $\delta=+0.04$ and its reversal. Report all 65 samples at $t=j/64$ through 1. Set absolute prediction errors $\epsilon_X=10^{-6}$ length units and $\epsilon_y=10^{-4}$ in normalized rate. I predict zero extra bits for the sampled clock history and one for the positions by 1 for both signs. These are design tolerances chosen before testing, without a laboratory noise estimate.
* **Scoring.** The predictor knows the calibration and prehistory. A single fixed-length label from an informed encoder precedes release. No updates are allowed. Any real prediction vector is allowed. At each prefix let $D$ be the maximum absolute difference. The exact two-state cost is zero bits for $D\le2\epsilon$ and one otherwise, by the midpoint and triangle inequality. Record the first strict crossing and bracket it with uncertainty. Score zero only if $D+U\le2\epsilon$, one only if $D-U>2\epsilon$, otherwise unresolved. A resolved opposite bit result fails that prediction. Do not equate this rule with a probability of identification or extend the sample score to all times.
* **Onset.** Evaluate the integral independently of the trajectories. Report $\Delta X/t^4$ at $1/16,1/8,1/4$. Require the first two signed estimates within 5% of $C$ and the doubling exponent between 3.9 and 4.1 on that first interval, with numerical uncertainty included. A resolved miss fails this finite-window forecast. The limiting power requires a separate argument. Check raw calibration and the analytic release acceleration from the density/current equations to absolute $10^{-8}$ and preserve a separate early trajectory estimate. Test reflection against the difference errors. A failure of exact symmetry beyond numerical uncertainty triggers an implementation audit.
* **Numerics.** Use a fresh solver, at least three simultaneous refinements and a larger box. Target 32, 64 and 128 sites per unit, time step at most a quarter of the spacing, half-width 32 and a 48 control. Seek a second implementation with a different spatial discretization. For each sampled contrast use four times the largest available change from finest to previous mesh, wider box or independent converged solver, plus $2\times10^{-12}$ absolute. Include a time-step halving on the primary pair. Use the maximum of these allowances over each prefix. Require a decreasing mesh difference or changes below the floor. Report charge drift above $10^{-8}$, missing comparisons, losses and nonconvergence. Treat affected claims as unresolved. These are empirical resolution checks. They do not enclose continuum error.
* **Adverse tests.** Include zero and half drives, other angles 0.60 and 1.30, lengths 1 and 4, intermediate coefficients from 0 to 1/3, a gradual switch, a finite aperture, perturbed preparation and access to a species tag. Only the matched instantaneous step has the stated onset forecast. Predict a coefficient linear in the hidden parameter on that branch. Preserve any breakdowns. Generalize the information bound with explicit assumptions on accessible measurements and dynamics.

A separate audit concerns an already observed return-time spread when the material state is held fixed and the surrounding field is changed. Its results are retrospective. Check the original six failed energy controls, a passing speed, work and flux quadrature, field resolution and the interventions separately. Retain the old readings even if a diagnostic changes. No numerical result here would establish that a laboratory can conceal a material label.
