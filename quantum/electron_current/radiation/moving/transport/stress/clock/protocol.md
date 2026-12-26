# Can a bound clock weigh its own tick?

Relative Infinity™ · Prospective dynamical tests · 26 December 2026

The contributed note and stationary calculation already give the masses, visibility, uniform derivatives and free neutral control. These are known targets. The [earlier ring](../challenge.md) used two preparations. The [independent lapse and strain](../metric-protocol.md) used one binding strength. Test the following extensions before any new numerical results. Use one spatial dimension, $c=\hbar=1$, bare mass sum one, $a=0.2$, $b=0.8$, $M_0=0.98$. No laboratory signal is being fitted.

## One fixed matrix

Prepare a neutral doublet of equal mass and charge, and a single contact $\lambda_0(1+\eta\sigma_x)$ where 1 denotes the identity. Fix the base strength once per flat regulator at $M_0$ with mixing off. Use the positive square root of the reduced squared operator and the ordinary reduced norm. Keep both bound states and the unbound modes in the direct clock test. In the continuum

$$
\Pi(S)=\int_0^1\frac{dz}{4\pi[za^2+(1-z)b^2-z(1-z)S]},
\qquad \lambda_0=1/\Pi(M_0^2).
$$

For $\eta=0.01$ predict $M_1=0.979640692682$, $M_2=0.980356707217$, period $8775.220338$, visibility $0.999963139189$ and channel A minimum $0.000018430405$. Require absolute continuum errors below $10^{-10}$ in masses and visibility and $10^{-4}$ in period. Use independent parameter and spatial momentum integrations. At $\eta=0.001,0.0001$ expect periods near 87752 and 877517 within 0.1%. Include zero mixing and the first-order change of each state's energy. Never divide by the vanishing gap.

## Direct clock and receiver

Use the [transport symbol](../rule.py) and neutral filter with periodic momentum, resolving the even relative waves. At rest the two blocks have diagonal $D^2=(\omega_a+\omega_b)^2$ and rank-one attraction $(1\pm\eta)\lambda_0|f\rangle\langle f|$ with $f^2=(1/\omega_a+1/\omega_b)/2$ times the squared filter and quadrature weight. Diagonalizing the constant exchange in channel space is allowed. Propagate wavefunctions with the full positive generators. Only the scorer may use the cosine law.

* Prepare an equal coherent sum, align the signs at zero relative momentum and sample at 33 equally spaced times over two continuum periods, inclusive. Also reverse the initial relative phase, and average over four equally spaced phases. Compare the projected probabilities with $(1+V\cos(\Omega t))/2$ and its reversal using the independently calculated overlap and gap. At fixed pitch the algebraic check uses the unsimplified eigenvectors. Require reversals to sum to one, dephasing to give half and total probability to remain one within $10^{-9}$. Require conserved free energy to $10^{-9}$ and bound residuals below $10^{-8}$. Test zero mixing at finite times and a single level.
* Vary relative box length 128 and 256 independently of pitch 1/2, 1/4 and 1/8. At 256 and 1/8 require maximum continuum trace error below 0.002, relative period error below 0.0002 and minimum within $10^{-6}$. Keep the coarse errors.
* Test preparation from the lower level with a rectangular bias $[\pi/(4t_p)] (P_A-P_B)$ for $t_p=4,40$. Use its source phase and switch-off as the reference. Require both bound populations above 0.48 and probability outside the doublet below 0.001. Propagate this actual output as an additional input.
* Couple a blank degenerate two-state receiver by $gP_A\otimes\sigma_x$ for duration $d$. Use the actual constant coupled propagator. Store the population of receiver state 1 after disconnection. Read once per fresh trial. Test pulse areas $gd=0,\pi/4,\pi/2$ at $d=1$, durations 0.5 and 2 at full area, and the identity instead of $P_A$. Compare at eight phases of one continuum cycle. For full area require a receiver range above 0.98 for both preparations and error below 0.005 relative to the pre-contact A population. For half area compare with half that population to the same tolerance. Identity must contain no phase contrast, a disconnected receiver must remain blank, and the phase average must be within 0.001 of half at full area. Use lengths 128, 256 at pitch 1/2 and length 128 at pitch 1/4, also 256 at 1/4 for the full-area unit-duration test. Require norm and work balances within $10^{-8}$. Charge both switches and report leakage and disturbance, including the fate of coherence after tracing out the receiver. The pulse schedule, phase alignment, supply of blanks and inspection are external resources.

## Hold and release

Use $a,b\mapsto e^X(a,b)$ and $\Lambda(X)=\lambda_0(e^{2X}1+\eta e^{vX}\sigma_x)$ with $v=2$ or 0. Do not prescribe either output mass as a function of $X$. Recompute the poles. For a common stationary reference, measure an unwrapped beat phase in the neighborhood of a quarter flat period at $X=0$, with plateaus at $\pm0.002$ and $\pm0.001$. Extrapolate centered slopes with the two amplitudes. Keep the two channels and both signed sources.

At each positive mixing above require both universal logarithmic mass slopes and the fractional clock slope within $10^{-5}$ of one. With frozen conversion predict $1.00073620,0.99927495,-0.99997916$ at 0.01 within $10^{-5}$. Require the signed clock slope within 0.0001 of minus one at the other two strengths. Check $T|\alpha_2-\alpha_1|$ within 0.001 of $4\pi/0.98$ at the smallest mixing. Check the identity with the actual mean mass and mean slope within 0.001 at all three. Test also $v=1$ as an interpolation. Require the exact work of the static differential force along the ramp and the finite clock difference to agree to $10^{-5}$ relative for $v=0,2$. A held energy interval uses ideal state-independent support, no communication delay and external phase comparison.

For release project onto each isolated branch. Adopt the leading slow-background approximation
$H_i^2=E_{i,\mathrm{flat}}^2(-i\partial_x)-E_{i,\mathrm{flat}}^2(0)+M_i(X(x))^2$.
Compute flat dispersion from the moving pair integral at fixed coupling. Fit its curvature near zero before measuring acceleration. This assumes a local mass insertion and neglects derivative couplings. It is not a two-body simulation in an arbitrary metric.

Release a zero-mean-momentum Gaussian of position standard deviation $s=64,128$ on a ring of length $32s$. Use a linear ramp between $-6s$ and $6s$, flat plateaus beyond and a remote periodic return. Use either sign of the 0.002 source and zero. Compare centroid displacements at 64 and 128 time units, removing the constant drift and extrapolating the even-in-time quadratic coefficient. Use 256 and 512 sites, plus 1024 at $s=128,\eta=0.01$. Require flat inertia within $10^{-5}$ relative, unit probability and conserved energy to $10^{-8}$, and force reversal. At 512 sites and $s=128$ require each inferred $-\ddot x/\nabla X$ within 0.0002 of the mass slope. Require the signed difference for frozen conversion within 2% of its prediction even at the smallest mixing. A mean acceleration match cannot pass the differential test.

## Stress of the interval

At $\eta=0.01$ use the same matrix in the two [static metric directions](../metric-protocol.md), the minimal rule, the signed parity convention, three amplitudes and both field signs. At transfer 2.59951690178 and 128 periods, test 12, 24 and 48 sites per period. Double the volume at 24 sites. Compare the difference in unnormalized slopes divided by the flat moving gap with the earlier conformal interval at matched grids. Require closure within $10^{-6}$, both volume changes below $2\times10^{-6}$, and strain magnitude below $10^{-4}$ at 48 sites with lapse within $10^{-4}$ of 0.173535. Repeat the 48-site strain with both contact variations frozen. Predict a missed strain bound. Keep all earlier volume and pitch failures. No transition probability follows from a static parity splitting.
