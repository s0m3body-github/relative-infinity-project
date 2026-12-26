# From a local count to three measurements

[Study](README.md) · [Frozen choices](protocol.md) · [Clock, ruler and ray](optics.py) · [Signed orbit forecasts](stellar.py) · [Tracking check](tracking.py)

## What is assumed and what follows?

Let $t$ label the common evolution, in units set by a stationary clock far from a spherical mass. Set $q=GM/c^2$, $u=q/r$ with isotropic coordinate radius $r$. We use $0<u<2$ throughout the exterior calculation. The clock fraction $f$ is the rate of a stationary clock relative to the distant one. The ruler $h$ converts coordinate lengths to local lengths. Neither an absolute rate of $t$ nor the source of the gravitational load is measured here.

| Step | Physical input | Consequence we can check |
| --- | --- | --- |
| Local work | Each reference cycle offers $N$ units and requires $N$ units. Move $b$ from the supply to the requirement. Carry unused work forward. | After $m$ cycles the count is $\lfloor m(N-b)/(N+b)\rfloor$ with zero initial remainder. Rounding costs less than one completion. |
| Source and composition | Assign the dimensionless load $x=2b/N$. Postulate stages with loads $x_i=w_i u$, $w_i\ge0$, $\sum_i w_i=1$ and multiply their long-run rate factors. | $g(x)=(1-x/2)/(1+x/2)$ and $f=\prod_i g(x_i)$. A fixed split specifies a clock at every radius. |
| Space | Choose $h=1/f$ or $h=(1+u/2)^2$. The latter makes $\sqrt h$ harmonic in the empty exterior. | Both have the same first spatial coefficient. Their critical rays can differ. |
| Motion and light | Assume universal metric motion, local Lorentz kinematics and geometrical optics, with a static nonrotating source. | One pair $(f,h)$ determines a test orbit, a spectral clock and a critical light ray. |
| Measurement | Use the published or archived instrument reductions, calibrations and uncertainties. | Different instruments read different functions of this history. A mismatch may implicate a physical assumption or the reduction. |

The load law, multiplication of stages and spatial response are extra hypotheses. Counting alone does not give them. Integer blocks realize rational loads, with a continuous limit for other values. Ordinary *comparisons* of two successive ratios have effective load $(x+y)/(1+xy/4)$ because $g(x)g(y)=g((x+y)/(1+xy/4))$. Dividing a fixed source load additively between physical stages is a different operation. Treating them as the same would silently change the hypothesis.

One stage with the harmonic ruler is the Schwarzschild exterior in isotropic coordinates. We explicitly import that control. Equal stages have $f=g(u/n)^n\to e^{-u}$. The limiting reciprocal exterior has [established precedents](https://doi.org/10.1103/PhysRevD.98.084048). The other control requires two independent checks, each with success fraction $1-u/2$. Its clock $(1-u/2)^2$ is outside the product family above.

## What Mercury measures

The symmetry explains the common leading coefficient. Reversing the bookkeeping transfer gives $g(-x)g(x)=1$, so $\log g$ is odd near zero. Its normalized slope is $-1$. Any fixed additive split preserves both facts. Under the receding-source convention for [Bondi’s Doppler factor](https://people.maths.ox.ac.uk/lmason/Sr/sr06.pdf#page=15), $k(v)=\sqrt{(1+v)/(1-v)}$, we have

$$
g(x)=k(x/2)^{-2}=\exp[-2\operatorname{artanh}(x/2)].
$$

Ratios therefore compose by adding rapidities. Identifying $x/2$ with a physical velocity would require another assumption. The symmetry argument applies to the smooth transfer law. The two independent checks break it.

Expand $f^2=1-2u+2\beta u^2+O(u^3)$ and $h^2=1+2\gamma u+O(u^2)$. Every split has $\log f=-u-(\sum_i w_i^3)u^3/12+O(u^5)$. Thus $\beta=\gamma=1$ for every split and its limit. In particular the cubic coefficients of the single and limiting clocks are $-1/4$ and $-1/6$. The two-check control has $\beta=3/4$, $\gamma=1$. The older linear-clock tracking control has $\beta=3/2$ under its original motion law. Keep these two failures separate.

[Park et al.](https://doi.org/10.3847/1538-3881/aa5be2) give $\beta-1=(-2.7\pm3.9)10^{-5}$ with a Cassini constraint. We compare prediction minus estimate with twice the quoted width. This is a reduced parameter test. It reuses the tracking campaign below. A match at this order cannot resolve higher powers of $u$.

## How one orbit gives two records

Here $\beta,\gamma$ describe a static spherical expansion. A source theory needs the other potentials for moving and extended matter before one can assign a full set of [ten post-Newtonian parameters](https://arxiv.org/pdf/1403.7377#page=29) or predict radiation. The [follow-up](../../../gravity/orbits/radial/derivation.md#what-a-dynamical-model-must-supply) sets out the missing source and signal tests.

Use $d\tau/dt=\sqrt{f^2-h^2 v^2/c^2}$ along a material trajectory with coordinate velocity $\mathbf v$. Varying $-mc^2\int d\tau$ gives, with $A=-d\log f/du$ and $B=d\log h/du$,

$$
\ddot{\mathbf r}=\frac{GM}{r^3}
\left[
-\left(A(f/h)^2+Bv^2/c^2\right)\mathbf r+
2(A+B)(\mathbf r\cdot\mathbf v)\mathbf v/c^2
\right].
$$

For example, the momentum per mass is $h^2\mathbf v/(d\tau/dt)$. Conservation of $f^2/(d\tau/dt)$ in this stationary field gives the velocity term when differentiating the momentum. The [orbit solver](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/gravity/orbits/s2_redshift/dynamics.py) integrates both ways from the fitted epoch. The same trajectory sets the direction and the clock rate at emission. Travel time, weak gravitational delay, bending, path change, frame offsets and spectrograph corrections enter the [observation model](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/gravity/orbits/s2_redshift/README.md). Light propagation to Earth retains that study’s weak-field approximations. It does not ray-trace a spinning source.

For the comparison here, take the covariance $C$ of the first half of each archived GR error sample. Evaluate $D(z)=\sqrt{z^T C^{-1} z}$ for each prediction minus the observations and for its difference from the archived GR prediction. The reported tail is $(1+\#\{D_{\rm test}\ge D_{\rm observed}\})/(1+n_{\rm test})$ in the second half. That is a common scale for sensitivity. It does not calibrate a new null distribution for each law. The [earlier study](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.20.1/gravity/orbits/s2_redshift/README.md) separately simulated model-specific errors. Changing the flagged observation also changes the dimension of the vector.

## A bound for every nonnegative split

The rapidity form also gives the short proof. For $0\le y<1$, $\operatorname{artanh}y\ge y$. Applying this to each $w_i u/2$ gives $-\log f\ge u$. The physical content lies in the prescribed load, the fixed weights and the choice of ruler.

The optical index in these coordinates is $h/f$. For a null ray with a turning point at $r$, the impact parameter there is $rh/f$ by conservation of energy and angular momentum. Assume a transparent exterior extending through the outer unstable circular ray and an absorbing interior inside it. The threshold is $b_{\rm crit}/q=\min_u h/(u f)$. At the minimum $u(A+B)=1$. For fixed weights $uA$ is a sum of increasing terms $u w_i/[1-(uw_i/2)^2]$. Also $uB$ is either $uA$ or $u/(1+u/2)$. The limiting and two-check clocks give $uA=u$ and $u/(1-u/2)$ respectively. This proves uniqueness in the stated domain since the sum starts at zero and exceeds one by $u=1$.

For $0\le x<2$, $d\log g/dx=-1/(1-x^2/4)\le-1$. Integrate from zero and sum over the stages. Then $f\le e^{-u}$. With a reciprocal ruler,

$$
\frac{b_{\rm crit}}{q}=\min_u \frac{1}{u f^2}
\ \ge\ \min_u\frac{e^{2u}}{u}=2e .
$$

Equality is approached by arbitrarily fine equal stages at $u=1/2$. Thus **no additive division of the load, including an unequal one, can reduce this ruler’s fractional excess below $2e/(3\sqrt3)-1$**. With one stage the impact is $(11+5\sqrt5)/4$. With that very same clock and the harmonic ruler the impact is $3\sqrt3$. This is an explicit counterexample to blaming the clock alone. Spin, material emission, a different ruler, nonadditive loads or a reflecting surface need their own calculations. This inequality concerns a predicted critical ray. Inferring one from an image requires additional physics.

## How far can either family move?

The [finite station and ray tests](../../../gravity/orbits/radial/README.md) extend this comparison at fixed mass. For $x=q/b$ with invariant impact parameter $b$ and $p_3=\sum_i w_i^3$, bending from and to infinity is

$$
\begin{aligned}
\alpha_{\rm reciprocal}&=4x+4\pi x^2+(48+2p_3/3)x^3+O(x^4),\\
\alpha_{\rm harmonic}&=4x+(15\pi/4)x^2+((127+p_3)/3)x^3+O(x^4).
\end{aligned}
$$

The reciprocal areal radius reaches a minimum at $uA=1$, deeper than the ray at $2uA=1$, if the surface permits both. Only one transfer in the product family has zero limiting lapse at $u=2$. In that reciprocal example the radial curvature projection diverges there at finite affine distance. A global horizon, collapse and emitted brightness require [additional physical information](../../../gravity/orbits/radial/derivation.md#minimum-area-capture-and-the-source).

### The critical impact interval

There is a complementary upper bound. The derivative of $-\log g$ increases for nonnegative loads. Integrating from $x$ to $x+y$ gives at least the integral from zero to $y$, so $g(x+y)\le g(x)g(y)$. Iteration gives $g(u)\le f\le e^{-u}$. At a fixed radius the critical-ray objective decreases with $f$ for both rulers. Taking minima preserves the inequalities. Every fixed split therefore lies between the exponential limit and one transfer **for each ruler separately**. This sandwiches a continuum of laws. It does not assert that every intermediate impact is realized by a specific microscopic rule.

The [second calculation](independent.py) minimizes the objective directly with 60-digit decimal arithmetic and compares each answer to the derivative-based solver. With 125 ternary search steps it checks three known extrema within $10^{-38}$ and the recorded floating-point results within $2\times 10^{-13}$ in units of $q$. These are numerical checks. The analytic inequalities establish the scope of the family bounds.

## Which tracking errors could calibration remove?

Use the [JPL records](https://ssd.jpl.nasa.gov/dat/planets/messenger.txt) and [archived forecasts](data/ranges.csv). A range residual is $y=c(T_{\rm pred}-T_{\rm obs})/2$ in metres. For a station group take $k$ distinct epochs and weights $a_i=1/\prod_{j\ne i}(t_i-t_j)$. The leading coefficient of the Lagrange interpolant gives $\sum a_i P(t_i)=0$ for every polynomial of degree at most $k-2$. Therefore

$$
\max_i |y_i-P(t_i)| \ \ge
\frac{\left|\sum_i a_i y_i\right|}{\sum_i |a_i|}.
$$

At each transmitter/receiver pair use first and last visits. For $k=3$ add the date nearest their midpoint. For $k=4$ choose the ordered interior pair minimizing total absolute deviation from the two calendar thirds. Break ties in chronological order. Each choice uses dates alone. [The implementation](tracking.py) uses the nominal UTC labels in seconds, exact rational arithmetic for the contrast and the printed durations. It stores both signs and magnitudes. A bound on the worst remaining pass is neither an RMS error nor a fitted offset. Changing the number of dates changes the selected visits and the eligible station groups. Refitting planetary forces or allowing discontinuous station errors falls outside the bound.
