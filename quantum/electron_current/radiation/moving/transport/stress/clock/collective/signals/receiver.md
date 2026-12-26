# A local clock in a switched field

[Overview](README.md) · [Initial plan](protocol.md) · [Delayed test](wait.md) · [Couplings](levels.md) · [Reproduction](runs.md)

## A source, field and receiver

Use laboratory time in the flat exterior with $c=\hbar=1$. The [material model](../scales.md) gives the binding derivatives of the emitter and receiver. Keep the two kernels and all three charged species with neutral mass 0.80 and conversion 0.01. Hold either level of the lightest pair on a spherical shell of radius $a=8$. A point clock at $R=30$ can use any of the three receiving pairs. It has no access to the emitter state. The apparatus supplies the exposure and an independent phase reference. A reference subjected to the [same rate change](../../../../../../../../../foundations/process_budget/realization/consistency.md) would be a different experiment.

The three choices are the unrestricted field, that field with both differential couplings multiplied by 0.01, and the projection of both the energy and charges onto shared neutral mass and shared strength changes. Write $c_{i\mu}$ for the projection of the chosen material derivative on mode $\mu$. Keep $N=7$ in the kinetic normalization even after projection. Use $\gamma=1/(4\pi F^2)=0.001$ and half this value. This gain fixes the size of the phase signal. It has no independent gravitational calibration.

Starting from zero field and velocity, take $f(t)=(1-\cos(\pi t/\tau))/2$ during $0<t<\tau$, zero before and one afterward. In single-mode units the radial variable obeys

$$
 (\partial_t^2-\partial_r^2+\mu^2)u_\mu(t,r)=f(t)\delta(r-a)/a,\qquad u_\mu(t,0)=0.
$$

The energy shift is $-\gamma N\sum_\mu c_{s\mu}c_{i\mu}u_\mu(t,R)/R$. The [time calculation](arrival.py) convolves $f$ with the difference of the direct and image kernels, each of the form

$$
 \frac{\Theta(s-d)}{2a}J_0(\mu\sqrt{s^2-d^2}),\qquad d=R-a,\ R+a .
$$

Indeed the Bessel equation gives the homogeneous wave equation inside the cone. The discontinuity at its edge supplies the one-dimensional impulse and the image enforces the boundary. The first possible arrival is at 22. In the static limit the radial value is $u_\mu^*=e^{-\mu R}\sinh(\mu a)/(\mu a)$, with limit one for the massless mode. The point detector accounts for the single shell factor.

For the free splitting $\Omega=M_2-M_1$ define

$$
 C_\mu=\frac{N c_{s\mu}(c_{2\mu}-c_{1\mu})}{M_s\Omega},\qquad
 B_T=\sum_\mu C_\mu\overline{u_\mu},\qquad B_*=\sum_\mu C_\mu u_\mu^* .
$$

The bar averages over one exposure of length $T$. Test $|B_T-B_*|<0.01$. The static error $|B_*-1|$ reaches 0.002541, $4.60\times10^{-7}$ and $1.24\times10^{-9}$ for unrestricted, reduced differential and shared fields respectively. The transient criterion isolates approach to each of those predictions. The [stationary ratio](levels.md) also divides by the mean response.

## What can a detector read?

Use a diagonal two-level Hamiltonian with the above shifts. A pulse prepares equal amplitudes on two material rails with one excitation. After free phase accumulation $\Phi$ the state up to a common phase is $(1,e^{-i\Phi})/\sqrt2$. For setting $k=0,1,2,3$ a mixer outputs the sum and difference of the first amplitude and $i^k$ times the second, divided by $\sqrt2$. The lower output flips an initially blank degenerate bit. Trace out both rails. Fresh identical preparations give

$$
 p_k=\tfrac12[1+\cos(\Phi-k\pi/2)],\qquad
 \widehat\Phi=\arg\big(p_0-p_2+i(p_1-p_3)\big).
$$

The phase reading uses only the local binary distribution. The external comparison divides the off minus on phase by $T\Omega\gamma M_s/R$, using the preparation calibration. At long exposures take the argument of the **relative** phasor to remove whole cycles. A single setting cannot distinguish both signs. The [blank, repeat and reversed-phase controls](arrivals.json) include this ambiguity, the identical complete preparation, the lost fringe with no mixer, and an unconditional bit flip. The gate balance counts the initial half splitting, half the change during exposure and the final mixer work, all relative to the instantaneous lower level. Maintaining the common energy, reference, source and fresh memory needs further supplies.

These are ideal probabilities. The material calculation omits internal excitations of the pair, radiation from the apparatus and backreaction. The [earlier sudden failures](../../dressing/receiver.md) for a resolved internal state still apply to that regime.

## The cost of the switch and a bound for all waits

In radial units subtract the coupling $fu(a)/a$ from the positive free field energy. The applied work is $W=-\int f'(t)u(t,a)\,dt/a$. The self Green function is $G_\mu(r,r)=(1-e^{-2\mu r})/(2\mu)$ or $r$ at zero mass. Completing the square gives the energy above the final displaced vacuum,

$$
 E_{\rm ex}=W+E_*,\qquad E_*=\frac{G_\mu(a,a)}{2a^2}.
$$

For the time integral exchange the order of integrations. At lag $s$ the weight $\int_s^\tau f'(t)f(t-s)\,dt$ is $[1+\cos y-(\pi-y)\sin y/2]/4$ for $y=\pi s/\tau$. The direct and image terms now start at 0 and $2a$. For the physical sum multiply each mode by $\gamma N c_{s\mu}^2$. A separate sine decomposition gives driven oscillators of frequency $\omega=\sqrt{k^2+\mu^2}$. The centered transform of $f'$ is $L(x)=\pi^2\cos(x/2)/(\pi^2-x^2)$ at $x=\omega\tau$, with $L(\pi)=\pi/4$. The residual oscillator energy gives

$$
 E_{\rm ex}=\frac1{\pi a^2}\int_0^\infty
 \frac{\sin^2(ka)}{\omega^2}|L(\omega\tau)|^2\,dk .
$$

Above $K>\pi/\tau$, use $|L|\le\pi^2/[k^2\tau^2(1-(\pi/(K\tau))^2)]$ and integrate $k^{-6}$. The omitted energy is at most $\pi^3/[5a^2\tau^4K^5(1-(\pi/(K\tau))^2)^2]$. At cutoff 64 the two energy calculations agree within $1.37\times10^{-12}$ in the higher order trials. This excludes the work of building or holding the material shell.

For a uniform bound take $b=1$ if $\mu\tau\le\pi$, otherwise $b=\min(1,\pi^2/[(\mu\tau)^2-\pi^2])$. The positive normalized ramp derivative gives $|L|\le1$, so $E_{\rm ex}\le b^2 E_*$. Evaluation at $R$ in the spatial energy norm has squared norm $G_\mu(R,R)$ by the Green equation. Averaging the oscillations multiplies each residual amplitude by $\operatorname{sinc}(\omega T/2)$, where $\operatorname{sinc}(x)=\sin(x)/x$. Cauchy–Schwarz then gives, for any exposure starting at or after $\tau+R+a$,

$$
 |B_T-B_*|\le\sum_{\mu>0}|C_\mu| b\sqrt{2E_*G_\mu(R,R)}
                  \min(1,2/(\mu T)).
$$

The massless transient has already passed. This is an analytical inequality evaluated with numerical masses and couplings. It is not an interval certificate for the material solver.

## A failure between two successful observations

The [time-domain records](arrivals.json) include a pre-arrival exposure $[0,20]$, a crossing exposure $[22,\tau+38]$ and two 64-unit exposures beginning at $\tau+38$ and $\tau+102$. The massless contributions in these four intervals are 0, 0.5, 1 and 1. The first interval has zero signal in every mode. Each row below uses 24 late observations and 12 bounds, across two kernels, two held levels and three receivers.

| Coupling | Rise | Largest absolute transient | Misses | Largest bound |
|---|---:|---:|---:|---:|
| Unrestricted | 2 | 14.2692 | 24 | 122.943 |
| Unrestricted | 32 | 0.223846 | 24 | 2.92501 |
| Unrestricted | 128 | 0.005782 | 0 | 0.178590 |
| Differential times 0.01 | 2 | 0.003212 | 0 | 0.048969 |
| Differential times 0.01 | 32 | 0.00003967 | 0 | 0.000663 |
| Differential times 0.01 | 128 | 0.00000114 | 0 | 0.0000407 |
| Shared | 2 | 0.000539 | 0 | 0.009300 |
| Shared | 32 | 0.00000343 | 0 | 0.0000718 |
| Shared | 128 | 0.000000293 | 0 | 0.00000444 |

The maximum change from orders 384 to 768 is below $2.70\times10^{-9}$. The discrepancy between the two gains' population inferences and the field calculation is below $5.06\times10^{-9}$ at the higher order.

After observing the two successful unrestricted readings, we [fixed another test](wait.md). Solve each oscillator after the ramp by subtracting its static displacement. A unit step leaves a negative cosine residual. Superpose delayed steps with weight $f'$ and average over the exposure. With $w$ the extra delay beyond $\tau+R+a$, each massive mode contributes

$$
 \overline u_\mu-u_\mu^*=-\frac{2}{\pi a}\int_0^\infty
 \frac{\sin(kR)\sin(ka)}{\omega^2} L(\omega\tau)
 \operatorname{sinc}(\omega T/2)
 \cos[\omega(\tau/2+R+a+w+T/2)]\,dk .
$$

Use the previous bound on $L$, $|\operatorname{sinc}|\le 2/(kT)$ and integrate $k^{-5}$. The tail per mode is bounded by $\pi/[a\tau^2 T K^4(1-(\pi/(K\tau))^2)]$. Multiply by absolute weights before summing. The [spectral calculation](wait.py) uses 12-point Gaussian panels and cutoffs 16 and 32. The maximum change between cutoffs is $1.22\times10^{-8}$ and the largest weighted tail estimate at 32 is below $5.88\times10^{-8}$. These tail estimates exclude finite-panel quadrature error. We repeated the original retarded calculation at each selected maximum. Together with the previous two times the largest discrepancy was under $1.76\times10^{-9}$ at cutoff 32.

| Preparation | Worst signed departure on the grid | Extra wait | Misses in 6,156 | Affected pair and source combinations out of 12 |
|---|---:|---:|---:|---:|
| Unrestricted, rise 128 | −0.01841058 | 47 | 1,085 | 4 |
| Differential times 0.01, rise 2 | −0.00361688 | 59.75 | 0 | 0 |
| Shared, rise 2 | −0.00066222 | 56.5 | 0 | 0 |

The [worst unrestricted case](delays.json) uses the local kernel, upper lightest source level and equal-mass receiver. The two earlier deviations were −0.003994 and +0.002660. At wait 47 the direct result is −0.01841057865 and the spectral result is −0.01841057986. This is a counterexample to universal timing tolerance. Each extremum was selected after scanning. The samples share the same trajectories and cannot be interpreted as independent frequencies of failure. For the fastest switch the reduced differential coupling remains unresolved between samples and beyond the grid. The shared restriction has the stronger all-wait guarantee.

## How many copies would a reading take?

Let $\delta=0.01 T\Omega\gamma M_s/R$. Estimate all four probabilities with and without the source independently. By [Hoeffding's inequality](https://doi.org/10.1080/01621459.1963.10500830) the probability of any error above $\epsilon$ is at most $16\exp(-2n\epsilon^2)$ with $n$ copies per setting. The two components of a unit phasor each change by at most $2\epsilon$. The angle thus changes by at most $\arcsin(\sqrt8\epsilon)$. With $\epsilon=\sin(\delta/2)/\sqrt8$ the two phase errors add to at most $\delta$. A sufficient total at 95% confidence is $8\lceil\log(320)/(2\epsilon^2)\rceil$.

For a necessary condition, even grant exact knowledge of the reference. An estimator uniformly accurate to 0.01 with probability 0.95 would distinguish two equally likely responses separated by 0.021. Each pair of pure clock states has overlap magnitude $|\cos(2.1\delta/2)|$. For $m$ independent copies the squared overlap is its $2m$ power. The [optimal two-state discrimination bound](https://arxiv.org/abs/quant-ph/0410097) gives minimum error $(1-\sqrt{1-|\cos(2.1\delta/2)|^{2m}})/2$. Requiring error at most 0.05 bounds the squared overlap by 0.19. This allows even a joint measurement on the product states. It assumes the same exposure time on each copy.

| Exposure, shared field at rise 2 | Necessary copies | Sufficient copies for eight settings | Largest transient bound |
|---|---:|---:|---:|
| 64 time units | $6.72\times10^{15}$ to $1.65\times10^{17}$ | $3.29\times10^{18}$ to $8.07\times10^{19}$ | 0.00930 |
| One flat cycle | $3.57\times10^{11}$ to $3.58\times10^{11}$ | $1.75\times10^{14}$ to $1.76\times10^{14}$ | $6.79\times10^{-5}$ |
| 100 cycles | $3.57\times10^7$ to $3.58\times10^7$ | $1.75\times10^{10}$ to $1.76\times10^{10}$ | $6.79\times10^{-7}$ |
| 1,000 cycles | 357,302 to 357,825 | 175,135,456 to 175,391,560 | $6.79\times10^{-8}$ |

The [copy counts](delays.json) are estimates in floating arithmetic. The largest values exceed exact unit resolution. A thousand flat cycles require $8.78\times10^6$ to $4.34\times10^7$ time units per exposure. The maximum relative phase including tolerance is below 0.208 radians. The sufficient protocol consumes $1.54\times10^{15}$ to $7.62\times10^{15}$ total copy-time units even if multiple copies run simultaneously. No experimental coherence time or independent oscillator stability has been demonstrated here. These are bounds on sampling the **actual transient beat**. Estimating the stationary value to a single overall tolerance would also require a budget for transient bias and reference errors.
