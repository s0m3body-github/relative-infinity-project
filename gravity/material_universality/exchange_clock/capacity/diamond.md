# Can a finite event budget preserve boosts?

**Yes for a limited observable, with a price in fluctuations.** The most promising of the tested alternatives uses a finite number of randomly selected contributions to a scalar response. It avoids fixed spatial axes and recovers the correct ensemble mean in one space dimension. The squared response retains an error even at high density.

This test uses the [causal-set propagator of Johnston](https://arxiv.org/abs/0806.3083) as its starting point. The comparison added here is between three bounded input selections, on the same events, with a separate readout of the squared response. [Code](diamond.py) · [Boost and budget checks](test_diamond.py) · [Paired results](data/diamond.json)

## What is assumed and what follows

In units $c=\hbar=1$ let one impulse occur at the origin and one detector sample at a future timelike event. The region between them is a rectangle in null coordinates $u=t+x$, $v=t-x$. Its invariant area is $A=UV/2$ if the upper lengths are $U$ and $V$ in the two coordinates, or equivalently $\tau^2/2$ for endpoint proper interval $\tau$. Sample the interior by a homogeneous Poisson process of intensity $\rho$ per invariant area. Let $\mu=\rho\tau^2/2$ be the expected count and $z=m\tau$. A scalar response $F$ equal to twice the retarded Green function is updated by

$$F(q)=1-\frac{z^2}{4\mu}\sum_{p\prec q} F(p).$$

Here $p$ runs over interior events with both null coordinates smaller than those of $q$. The constant 1 is the direct source term inside its future cone. The coefficient is $m^2/(2\rho)$, independent of the future choice of receiver. The state includes the source marker, the earlier responses and any random marks used to select them. Events outside the causal future receive no impulse. The order used to evaluate unrelated events is arbitrary.

A boost rescales the two null lengths by reciprocal factors. It preserves the area, the order, interval products and coordinate ratios measured from the source. With the same random choices the computed field therefore agrees pointwise on the transformed realization. The probability law of the event set is also invariant. The [checks](test_diamond.py) compare identical events at rapidities −3, 1.5 and 5, plus a common rescaling at fixed dimensionless inputs. This construction already assumes the Minkowski cone and invariant volume. It does not derive that geometry from capacity.

For the full sum, each length-$k$ chain contributes $(-z^2/(4\mu))^k$. Its expected count is $\mu^k/(k!)^2$ since both coordinates must be ordered. The resulting absolutely convergent mean is

$$\mathbb E F=\sum_{k\ge0}\frac{(-z^2/4)^k}{(k!)^2}=J_0(z).$$

This is a retarded scalar wave response, with neither a normalized matter wave nor a microscopic detector specified.

## Three rules for at most 16 incoming amplitudes

When $L\le16$ events precede a vertex, use all $L$. Otherwise apply the selected rule at every vertex, including the detector.

* **Nearest in invariant interval** takes the 16 smallest positive $(u_q-u_p)(v_q-v_p)$ and weights each by $L/16$. It favors events near either light front.
* **Uniform** takes 16 without replacement, each weighted by $L/16$.
* **Stratified** divides $(u_p/u_q,v_p/v_q)$ into four equal intervals on each axis. Take one uniformly random event per occupied rectangle, weighted by its population. For many sparse rectangles fewer than 16 amplitudes enter the sum.

The last two rules have conditional expected sum equal to the full sum of the available responses. Marks are fresh at each event. Induction over the order, using linearity, gives the full response in expectation even **conditional on the entire event set**. No independence of earlier responses is required. The nearest rule lacks this guarantee.

The cap is on the amplitudes contributing to a vertex. Selection still examines the past and uses counts. Outgoing use of a given event is unrestricted. A Poisson interval has finite mean but no fixed maximum count. The source defines the region for stratification. These features matter in light of [the obstruction to an intrinsic finite-valency graph on an unbounded Lorentz-invariant sprinkling](https://arxiv.org/abs/gr-qc/0605006). This experiment supplies neither such a graph nor a bound on all physical work per region.

## Same field, two readouts

The node study generated 4,096 independent event sets for each expected count, with three values of $z$ on every set. An amplitude-sensitive instrument would average $F$. A square-sensitive instrument would average $F^2$. They differ by the variance after accounting for the square of the mean. The latter is a diagnostic of this proposed field model, with no identification as a measured quantum probability.

At the first zero $z=2.4048255577$ of $J_0$, the empirical mean squared signals were

| Expected events | Full | Nearest | Uniform | Stratified |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 0.029475 | 0.020127 | 0.031171 | 0.030639 |
| 64 | 0.006992 | 0.081192 | 0.013703 | 0.007793 |
| 256 | 0.001737 | 0.105726 | 0.009668 | 0.002395 |
| 512 | 0.000866 | 0.113720 | 0.008848 | 0.001434 |

At 512 events in expectation the paired results below use the same event sets. Errors are Monte Carlo standard errors on the means.

| Rule | Mean field at the zero | Mean square minus full mean square | Mean field at $z=3.831706$, target −0.402759 |
| --- | ---: | ---: | ---: |
| Full | +0.000816 ± 0.000460 | 0 | −0.402269 ± 0.000574 |
| Nearest | +0.333012 ± 0.000830 | +0.112854 ± 0.000536 | +0.138148 ± 0.002695 |
| Uniform | +0.002295 ± 0.001469 | +0.007982 ± 0.000201 | −0.394286 ± 0.006234 |
| Stratified | +0.000718 ± 0.000592 | +0.000568 ± 0.000025 | −0.402713 ± 0.001931 |

Nearest even changes the sign at the first negative extremum. Stratification reduces the excess square relative to uniform by about a factor of 14 at the zero. At $z=1$ the stratified field is 0.765450 ± 0.000150 against 0.765198. This last small difference is a sample fluctuation under the exact mean identity.

## Why increasing the event density alone leaves noise

Conditional on all coordinates and the final selections, average over the preceding selections. This replaces earlier responses by full responses. Conditional variance then gives a lower bound from just the randomness of the last selection. The full response approaches $f(u,v)=J_0(z\sqrt{uv})$ in normalized coordinates at high density. One way to see the mean-square limit is to expand two chain sums. Disjoint ordered tuples give the product of means, while every shared vertex removes at least one power of $\mu$. Absolute sums at any fixed positive lower density are bounded by the second moment of $(1+z^2/(4\mu))^N$ for Poisson $N$, allowing the termwise limit. Equivalently one can condition on one or two sampled vertices when averaging over past values. Their additional finite contributions vanish with increasing density.

For $K=16$, uniform $u,v$ in the unit square and equal cells $B$, the two lower bounds from the receiver alone are

$$
\left(\frac{z^2}{4}\right)^2\frac{\operatorname{Var} f}{K},
\qquad
\left(\frac{z^2}{4}\right)^2\frac{\sum_B\operatorname{Var}(f\mid B)}{K^2}.
$$

Sampling without replacement has a correction tending to one. The stratified fractions tend to $1/K$ in each cell. At the zero these limits are **0.007922** and **0.0005641**. The estimates use product Gauss–Legendre quadrature checked at orders 24 and 48. The observed paired excesses are close to these values. They include fluctuations from earlier events as well.

The next physical issue is whether one instrument can combine a finite number of amplitudes before squaring, without a new averaging parameter for every experiment. A real dynamical implementation must also account for selection, transmission, population counters and overlapping sources. This is a more demanding target than fitting the mean field.

[Study receipts](runs.md) · [Overall assessment](README.md)
