# How long can two finite rotors retain their alignment?

**Relative Infinity™ · 25 December 2026 UTC · Mathematical result and internal numerical checks**

Martin Hajduch proposed the uniform ensemble, exact H pulses, work floor and moving pilot. OpenAI Codex contributed the alternative schedule B, checks and controller analysis. [First registration](hold-forecast.md) · [Supplied schedule and smooth-controller registration](pilot-forecast.md) · [Three-use wave experiment](restore-record.md)

**For a prescribed isolated preparation, two finite pulses attain the maximum of two thirds.** With an additional recoiling controller the accepted fraction can change. Two calculations find a small positive shift at one common time, and account for its size using the signed area traced by the controller. The first claim has an analytical proof. The second estimate depends on numerical coverage of a regular inverse branch.

## 1. Prescribed preparation

For two rotors define $\theta=\phi-\psi$, $v=\dot\theta$, $\mu=II_p/(I+I_p)$. The interaction is $\kappa(t)(1-\cos\theta)$. The equal and opposite torques conserve $\ell+m$. At fixed total angular momentum the canonical relative variables are $(\theta,\mu v)$, and $\dot v=-(\kappa/\mu)\sin\theta$. Take independent uniform $|\theta_i|\le D$ and $|v_i|\le V$. The spring is off initially and after release. Each trial follows the same prescribed preparation. There is no dissipation, extra active degree of freedom, feedback or selection.

Choose the lift with release angle $a$ nearest zero, and set $d=a+Tv_f$. Holding continuously within $0<w<\pi$ is equivalent to $|a|,|d|\le w$. Using a separately wrapped endpoint would accept some full turns. The hold area in $(a,v_f)$ is $4w^2/T$. The initial rectangle has area $4DV$, with $D\le\pi$. Hamiltonian evolution at common time preserves this area, giving

$$
P_{\rm hold}\le \min(1,w^2/(DVT)).
$$

Here $D=\pi/4,\ V=\pi/256,\ w=\pi/8,\ T=24$ give $2/3$. For a free wait $t_r=0$ or $42.25$ no turn is possible. The intersection length for speed $v\ge0$ is $2w-Tv-\max(0,t_rv-D+w)$. Integrating from zero to $V$ and dividing by $2DV$ gives $13/32$ and $68623/173056$ respectively.

### A finite-width certificate for both pulse schedules

Each pulse lasts $1/8$ with 42 free units between. Use the actual sine throughout. H uses heights $4/21,11/21$ in $\kappa/\mu$ and integrated strengths $1/42,11/168$. B uses $1/5,8/15$. B was registered before the H parameters arrived. Both schedules were frozen before their tests.

Here is a common check independent of the impulse-error calculation in Martin's note. Scale angle by $w$, time by $T$ and velocity by $w/T$. The input has half-widths $2,3/4$. The target consists of $x,y\in[-1,1]$ with release speed $z=y-x$. Write $S(x)=\sin(wx)/w$, $L=7/4$ for the drift and $\delta=1/192$ for a pulse. The normalized impulse coefficients $(K_1,K_2)$ are $(4/7,11/7)$ and $(3/5,8/5)$ respectively.

Run any target point backwards. In the second pulse the speed never exceeds $2+1.6/w$, so the excursion is below 0.032. Now $|S|\le1.032$ on the trajectory, improving that excursion to below 0.020. The post-inversion angle is $x+e$ with $|e|<0.020$. The speed is

$$
z_1=y-x+K_2 S(x)+r,\qquad |r|\le1.6(0.020)=0.032.
$$

Since $1\le K_2\operatorname{sinc}(wx)\le1.6$ and $|\operatorname{sinc}(wx)|\le1$, we have $|z_1|\le1.632$. Here $\operatorname{sinc}(u)=\sin(u)/u$ by continuity. The next angle is $X=x+e-Lz_1$. For both schedules $|1+L-LK_2\operatorname{sinc}(wx)|\le0.071$, using $\operatorname{sinc}(u)\ge 1-u^2/6$ in this interval. Thus

$$
|X|\le1.75+0.071+0.020+1.75(0.032)=1.897.
$$

The first pulse adds an excursion below $\delta(1.632+0.6/w)<0.017$, so $|x_i|<1.914$. Put $\alpha=\operatorname{sinc}(wX)>0.907$. Its inverse speed satisfies

$$
|z_i|\le |1-LK_1\alpha|\,1.632+K_1(1.020+0.017).
$$

For H the first factor is below 0.093 and $|z_i|<0.745$. For B the factor is at most 0.05 and $|z_i|<0.705$. This strictly contains the entire preimage of the hold set inside the starting rectangle. The map is invertible. Both finite schedules therefore attain $2/3$ exactly. The stationary antipode $(\pi,0)$ remains stationary under every such cosine pulse. Alignment of an arbitrary input is a different objective.

### Work throughout the ensemble

With the spring off at both ends the signed supplied work is $W=\int(1-\cos\theta)d\kappa=\mu(v_f^2-v_i^2)/2$. At saturation the successes fill the square in $(a,d)$ uniformly. Their mean $v_f^2$ is $2w^2/(3T^2)$. Even if failures had zero final kinetic energy, averaging across the entire ensemble requires

$$
\mathbb E W\ge\mu\left(\frac{2w^2}{9T^2}-\frac{V^2}6\right)
=\frac{37}{288}\mu(w/T)^2=0.00003439588785\ldots\,\mu.
$$

**A strictly higher necessary floor.** The scaled cylinder has circumference 16. The input area is 6, the successes occupy 4, and the failures must occupy 2 outside the successful parallelogram. For $|z|\le2$ the available width there is $14+|z|$. Among sets of area 2, the least possible integral of $z^2$ fills the available part of the central band $|z|\le a_*$ first. Exchanging any outer mass with unused lower speeds reduces the integral. Thus $28a_*+a_*^2=2$ and $a_*=\sqrt{198}-14$. Add

$$
\frac{\mu(w/T)^2}{12}\left(\frac{28a_*^3}3+\frac{a_*^4}2\right)
$$

to obtain $0.00003447148617\ldots\,\mu$. This relaxation allows shapes that may be dynamically inaccessible. Neither floor is a universal cost per bit.

[Blinded problem](area-review-question.md) · [Independent internal derivation](area-review.md) · [Additional cross-check](limits-review.md). The first internal reviewer constructed a third schedule with drift 40 and shorter smooth pulses, derived the same packing principle and proposed a recoil argument in a limit. Its asymptotic argument is preserved for review separately from the numerical evidence for the drift-42 controller.

## 2. Numerical checks

For the mechanical runs $I=I_p=2$, $\mu=1$, and total angular momentum zero. The same 262,144 pseudorandom draws were paired across H and B, independently of the midpoint grid. These are numerical samples of a prescribed distribution. No external party controlled or blinded the sampling.

| Case | Exact fraction | Midpoint $1024^2$ | Uniform sample | Sample standard error under forecast |
|---|---:|---:|---:|---:|
| Immediate | 0.40625000 | 0.40625000 | 0.40571594 | 0.00095924 |
| Coast | 0.39653638 | 0.39653969 | 0.39726257 | 0.00095543 |
| H | 0.66666667 | 0.66661263 | 0.66581345 | 0.00092071 |
| B | 0.66666667 | 0.66665268 | 0.66563416 | 0.00092071 |

At $512^2$ H scored 0.66660309. At $1024^2$ the refined Runge–Kutta and drift-kick solvers gave the same H count. Mean gross switch input was 0.04216325 and mean net work 0.00011548916. B needed 0.00011039975 net. The H signed work defect was below $8\,10^{-16}$ for refined RK and $9\,10^{-11}$ for refined drift-kick. On 4,100 inverse boundary points the H initial maxima were 0.713394 rad and 0.0104049 rad per unit time. The determinant error was below $10^{-9}$. The independent two-momentum check gave zero total angular drift. [Records, convergence and failures](hold_results.json) · [Solver](hold.py) · [Checks](hold_score.py)

### Moving through abrupt steps

The step controller converts kinetic energy to potential energy on entry and recovers potential energy on exit. The controller coasts in each constant window. Its velocity sets the actual pulse duration. Each failed entry reflects and terminates the trial. A transit over eight time units is censored at the incident side. All remain in the denominator. This comparison measures a free hold from **individual exits**.

| H normalized incident energy | First hold at $1024^2$ | First and second reflections | Censored | Mean transit of completed pairs |
|---:|---:|---:|---:|---:|
| 0.03 | 34.6926% | 288,768 and 327,916 | 48 | 42.39427 |
| 4 | 66.6584% | 0 | 0 | 42.25094 |
| 64 | 66.6599% | 0 | 0 | 42.25006 |

With 25 free length units between pairs, use 16 at $256^2$ gave 11.02% for no pulses, 26.82% for timed H, 24.22% for moving H at 4 and zero holds for moving H at 0.03. Only four of 65,536 low-energy histories entered the last attempt. The two refined integrators agreed on those counts. The $128^2$ mid-energy score was 24.32%. These are per-use fractions of the original ensemble. A failed hold can be followed by a later success if the apparatus is still in service. No rotor was cooled between passages. A finite track was supplied. The mid-energy case retained at least 3.86 kinetic units at the sixteenth exit. Simple exhaustion of energy does not explain the loss of alignment.

## 3. Smooth controller and the excess area

Use $M=2E$ with initial speed one and $H_c=P^2/(2M)+\kappa(y)(1-\cos\theta)$. The [two smooth gates](pilot-forecast.md) have the H integrated strengths at unit speed. Dynamics give $\dot P=-\kappa'(y)(1-\cos\theta)$. All trials use deadline 42.375 and the same free hold through 66.375. Every sampled case reached the far side before release. At $E=4$ the last sampled exit was 42.25354.

| Preparation | Direct $1024^2$ | Inverse area estimate | Excess over $2/3$ | Empirical area allowance |
|---|---:|---:|---:|---:|
| Timed smooth | 0.66656113 | 0.666666666667 | consistent with zero | $1.02\,10^{-10}$ |
| Moving 4 | 0.66658974 | 0.666682501344 | $1.58347\,10^{-5}$ | $1.09\,10^{-10}$ |
| Moving 64 | 0.66657448 | 0.666667655350 | $9.88683\,10^{-7}$ | $1.01\,10^{-10}$ |

The grid counts are too coarse to detect the excess. The [first calculation](pilot.py) eliminates longitudinal momentum by total energy on positive-speed paths and integrates both controller work and impulse separately. The independent discrepancies stayed below $3.1\,10^{-9}$. It follows the derivative by complex increments and integrates the inverse determinant over the target with Gaussian orders 12, 24 and 48 per axis. The allowance uses the registered step and order differences. The finest pullback error was below $1.3\,10^{-14}$ at 4. The slider ended with a position standard deviation of 0.000679 and momentum standard deviation of 0.000160. Their respective correlations with initial squared angle and final squared speed were approximately $-0.741$ and $-0.992$.

**Why the extra area is possible.** With a fixed incoming controller state, pull back the full symplectic form at one common deadline. In the $\mu=1$ units used here, on a regular inverse branch,

$$
d\theta_i\wedge dv_i=da\wedge dv_f+dy_f\wedge dP_f.
$$

Integrate over the successful region and use the positively oriented boundary. For one branch covering the whole target inside the initial rectangle,

$$
P_{\rm hold}-\frac23=\frac{1}{4DV}\oint (y_f-y_*)\,dP_f .
$$

Any constant $y_*$ works. A controller finishing in one fixed state cannot supply this correction. Even a variable final state constrained to a single-valued graph $P_f=F(y_f)$ gives zero signed loop area under these assumptions. A positive correction requires a nonzero signed area, beyond mere variation of arrival times. This says nothing about a reset mechanism.

The [separate backward calculation](contour.py) integrates actual slider momentum using six-stage Gaussian collocation. On each edge it solves for the final momentum and free wait needed to recover the common incident velocity and time. It compares the initial rotor boundary area to the controller loop integral by Legendre interpolation. It uses neither the forward tangent code nor energy elimination. At 4 the two estimates of the probability are 0.666682501344436 and 0.666682501344431. At 64 both give 0.666667655350 to twelve decimals. This is a retrospective numerical check, by the same collaboration. The contour and quadrature calculations sample the inverse, and neither certifies global injectivity or truncation error.

[First attempt](pilot_first.json) · [Recovered comparison](pilot_results.json) · [Boundary check](contour_results.json). The first reduction lost the 40 timed count packets because a zero momentum column was a scalar. The correction broadcasts the zeros, adds a regression and recomputes only those packets. Every original inverse and moving count is retained.

## Related work and limits

[Dupays, Spierings, Steinberg and del Campo](https://arxiv.org/abs/2104.00999) study expansion and kicks for controlling the momentum distribution of scale-invariant quantum gases. Here the objective is uninterrupted angular retention for a specified uniform classical ensemble under bounded-time sine torques. The geometric bound uses standard Hamiltonian area preservation. The schedule, work estimate and controller correction need specialist review before any claim of novelty. A mechanical hold alone cannot establish that the apparatus predicts the next sign. See the [actual oscillator comparison](restore-record.md).
