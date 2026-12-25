# Can we choose preparations that a pulse resolves more efficiently?

**Relative Infinity™ · Active Observability · 25 December 2026 UTC**

This prospective test uses [the same law](hidden-state.md) and [the same directional rotation](pulse-forecast.md). Earlier uniform occupation tests and the leading slope are known. These new grid and two-copy comparisons at finite times have not been run. OpenAI Codex contributed to the design. This is a numerical experiment with ideal controls, not a laboratory finding.

## One copy

Write $c=(1-p-ih,p+ih)$ with $h^2=p(1-p)$ and take both signs in the interior. For a common nonzero rotation $b$ let $J=4(1-\cos 0.85)\sin(2b)$. Put $Z$ equal to the change of $\log(U/V)$ after the instantaneous rotation, where $U,V$ are the summed directional fields at zero. Subtracting a common calibration cancels from all contrasts below.

At release the state-dependent part of the slope divided by $2\lambda J$ is $z=(-ph,p^2)$. Uniform occupation $p=j/M$ gives a smallest maximum-norm gap $\sqrt{M-1}/M^2$. Instead choose **uniform radius** $p=(j/M)^{2/3}$ so $\|z\|_2=j/M$. Distinct radii differ by at least $1/M$ in Euclidean distance. Opposite signs on a common interior radius are separated horizontally by $2(j/M)\sqrt{1-p}$. We predict a maximum-norm gap at least $1/(\sqrt{2}M)$ in the slope limit. This changes the allowable preparations. It cannot improve a given unknown state's precision by relabelling it.

## Two matched copies with a physical swap

On a second identically prepared copy exchange the two internal components in each propagation direction just before the same pulse. This sends $(p,h)$ to $(1-p,-h)$ and leaves the resting sums unchanged. It requires a controllable exchange and a second measurement. Put $\Delta Z=Z_{\rm original}-Z_{\rm swapped}$ and form the two real numbers

$$
D(t)=\frac{(2\operatorname{Re}\Delta Z,\operatorname{Im}\Delta Z)}{2Jt}
\longrightarrow\lambda(-2h,2p-1).
$$

For positive unknown $\lambda$ the radius gives the coupling and the direction gives the state, even at either endpoint. At zero coupling this identification fails. For $p=(1-\cos\theta)/2$, $h=\sin\theta/2$, choose $2M$ equally spaced angles including zero. The predicted minimum Euclidean distance in the processed slope is $2\lambda\sin(\pi/(2M))$. The circle bound concerns this metric and these interventions. Compare practical identification separately in the original four raw coordinates with equal bounded errors.

## Numerical decisions

Use $m=1$, angle 0.85, $b=\pm\pi/24$, $M=8,16,32,64$, both endpoints and both interior signs. Reuse the nested sets. Compare the uniform and radius grids for one copy at $\lambda=1/3$. For the two-copy angle grid take $\lambda=0,0.18,1/3,0.48$. Keep times $1/256,1/128,1/64$. Each record starts at $t=0^+$ on the same input. Controls are noiseless except for numerical errors. Explore the error budget with closed independent per-coordinate radii of $10^{-6}$ on each raw complex change. Hardware, timing and calibration errors are not included.

* At $1/256$ for each sign and each $M$, predict a minimum single-copy maximum-norm gap on the radius grid greater than 1.5 times the uniform gap and at least $0.98/(\sqrt2 M)$ after dividing by $2|\lambda J|t$.
* For every positive coupling, sign and $M$ at $1/256$, predict a minimum processed two-copy Euclidean gap within 2% of the circle value. Across the full 128 states predict absolute errors below 0.01 in $\|D\|_2$ as an estimate of $\lambda$ and below 0.02 in each of $(1+D_y/\|D\|_2)/2$ and $-D_x/(2\|D\|_2)$ as noiseless estimates of $p,h$. At zero coupling require $\max\|D\|_2<10^{-7}$ and abstain. A raw four-coordinate contrast above twice the measurement error guarantees separation with known coupling. Report this separately from joint estimation.
* The longer times are exploratory. Keep every failure. A failed gate challenges the finite-time prediction. The exact slope needs a separate proof.

Use periodic Fourier derivatives on $[-32,32)$ with 32 and 64 cells per unit length and 4 and 8 RK4 steps to the last time, plus 16 steps at 64. Use separately implemented sixth-order centred differences on $[-8,8)$ with 128 cells per unit and 16 steps. At each setting use the 64-cell, 16-step Fourier raw readings as centre. Set $e$ to four times the largest absolute quadrature difference from any other method over all states in that family at that time plus $2\,10^{-13}$. Allow $2e$ on each raw gap. Allow $\delta=\sqrt5\,e/|Jt|$ on a processed vector or its norm and $2\delta$ on its gap. Allow $\delta/\|D_{\rm centre}\|_2$ per inferred state coordinate when the denominator exceeds $\delta$. An interval straddling a decision boundary is unresolved. The allowances are numerical sensitivity estimates. No rigorous enclosure or independent human verification is claimed.
