# Pairs that look trained

[Question](survival-plan.md) · [Calculation](survival.py) · [All trials](survival.json) · [First reduction with a failed test](survival-first.json)

## Formation and persistence are different tests

In the two-particle sector write $d=x_1-x_2$ and factor out $\exp[iK(x_1+x_2)/2]$. At total momentum $K\in[-\pi,\pi)$ the relative Hamiltonian hops by $-2\cos(K/2)$ and has a single on-site potential $U$ at $d=0$. Insert $b_K(d)=C\rho^{|d|}$ in the free recurrence and match the central equation. For $U\ne0$, writing $u=|U|$,

$$
L=\sqrt{u^2+16\cos^2(K/2)},\quad E_b=\operatorname{sgn}(U)L,\quad
\rho=-\operatorname{sgn}(U)\frac{4\cos(K/2)}{L+u},\quad C=\sqrt{u/L}.
$$

The continuum at fixed $K$ has $|E|\le4|\cos(K/2)|$. Both signs of the potential put the bound level outside it. See [Valiente and Petrosyan](https://arxiv.org/abs/0805.1812) for this standard result and [Winkler et al.](https://doi.org/10.1038/nature04918) for repulsively bound atom pairs. No local binding instruction enters the dynamics. The finite hopping band is essential to this example.

Let $\Pi$ project onto these orbitals in each translation sector. The unchanged two-particle generator commutes with $\Pi$. A pure incident scattering state cannot acquire a bound component. An initially double-occupied site already has bound weight averaged over $C^2$. The [measured walks](walks.md) start that way. A three-particle interaction changes this argument because the projection on a chosen pair need not commute with the other contacts.

## Release, restore, ask

A tester switches off $U$ for time $\tau$, optionally changing the phase on each forward hop to $A$, then restores the original Hamiltonian. This prescribes external work and a clock. In relative momentum $p$ the released energy is $-4\cos(K/2-A)\cos p$. Define

$$
z_A(K)=\int_{-\pi}^{\pi}\frac{dp}{2\pi}
\left|\frac{C(1-\rho^2)}{1+\rho^2-2\rho\cos p}\right|^2
e^{4i\tau\cos(K/2-A)\cos p},\qquad s_A=|z_A|^2.
$$

A successful ideal bound-band test multiplies the initial amplitude in each $K$ sector by $z_A$ before renormalization. The sector is one-dimensional within the band. With $s=s_0$, let $M_m=\langle s^m\rangle$ under the original momentum weights. The probability of passing all $m$ trials is $M_m$. Conditional on those passes the weights have been multiplied by $s^m/M_m$. The next-pass chance $R_m$ obeys

$$R_m=M_{m+1}/M_m,\qquad
R_{m+1}-R_m=\operatorname{Var}_m(s)/R_m$$

whenever the conditioning event has positive probability and $R_m>0$. This is an identity for selection on any fixed survival probabilities. At a single $K$ there is no improvement. With another test having success function $r$, the increment is $\operatorname{Cov}_m(s,r)/R_m$, of either sign. Replacing the accumulated amplitudes with positive square roots of the same momentum weights, or removing coherence between sectors, changes none of these band probabilities. A position-sensitive future measurement could distinguish the preparations.

For uniform $K$, $U=-2$, $\tau=0.5$ the [registered example](survival.json) gives

| Earlier passes | Fraction retained | Pass the same release | Pass with $A=\pi/2$ instead |
|---:|---:|---:|---:|
| 0 | 1 | 0.865693 | 0.697807 |
| 1 | 0.865693 | 0.868416 | 0.684662 |
| 16 | 0.163245 | 0.930121 | 0.366281 |
| 100,000 | 0.001262 | 0.999995 | 0.050139 |

The survivors perform worse under the changed release at 16 passes for 15 of 16 strength-duration combinations. Keep the exception $u=1,\tau=1$ with a gain of 0.00205. Changing the sign of $U$ changes the sign of $\rho$ and conjugates the return amplitude by $p\mapsto p+\pi$.

An uninterrupted release of duration $16\tau$ gives 0.215723 final bound weight. This tests only the final return. The success fraction in the table requires every intermediate test to pass. Reversing a single uninterrupted pulse restores the whole wave. Reversing after selection still costs the next conditional success probability. With unchanged hopping the mean work of switching the interaction off and on is $U(\Pr_{\rm end}(d=0)-\Pr_{\rm start}(d=0))$ before detection, +0.435647 for the first pulse. No cost is assigned to making a perfect projector, storing the record or resetting the apparatus. There is no autonomous detector in this calculation.

## Why the last survivors appear invulnerable

For fixed nonzero $U$ and $\tau>0$, $s=1$ only at $K=\pi$ modulo $2\pi$ in the infinite-chain integral. Everywhere else the phase is nonconstant on a density of full support. Put $\delta=K-\pi$. The orbital tends to a single site, the momentum density tends to uniform, and the variance of $\cos p$ tends to $1/2$. Consequently $s=1-2\tau^2\delta^2+O(\delta^4)$. Analyticity and reflection give even powers. The complement of a neighbourhood of that maximum decays exponentially in $m$. Integrating the local Gaussian with measure $dK/(2\pi)$ gives

$$M_m\sim\frac{1}{2\tau\sqrt{2\pi m}},\qquad
1-R_m\sim\frac{1}{2m},\qquad
\langle s_{\pi/2}\rangle_m\longrightarrow J_0(4\tau)^2.$$

For the middle result integrate $(1-s)s^m$ in the same neighbourhood and divide by $M_m$. The switched limit is the uniform relative-momentum integral at the protected momentum. A discrete uniform grid with an exactly protected bin eventually plateaus at its weight. At $m=100000$ the illustrative 256-point grid already gives 0.00390625. The 16,384-point grid gives 0.00126159. This is a grid effect in the approximation to a continuum ensemble.

The original test mistook the increment after zero passes for the increment after one pass in an illustrative two-value distribution. They are 0.125 and 0.075. The original tail normalization counted the two endpoints as two maxima. Both errors are retained in the first reduction. The corrected calculation used 256 internal momentum samples, cross-checked against 512 with 4,096 total momenta, and an independent 257-site open relative chain at six momenta. The largest amplitude difference there was $2.67\times10^{-14}$. At 100,000 passes the ratio to the asymptote differs from one by less than 0.00031 over the grid of strengths and durations. This is a numerical check of the continuum result.
