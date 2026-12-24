# How much gravity does one clock need?

Release a clock and a nearby mirror from relative rest on the model’s initial comoving slice. The clock sends a flash, receives its reflection and immediately sends it back. Its readings at the first emission and the two returns give two successive round-trip durations. Each duration multiplied by $c/2$ gives the clock’s radar distance to the corresponding reflection. A spatial length at a common time requires a slice and a path. [Radar distance](https://arxiv.org/abs/0708.0170)

In the metric below, a constant directional tide is the relative acceleration per unit proper separation of the comoving bodies. A positive tide lengthens the second trip and a negative tide shortens it over the stated range. Under that assumption the two echoes determine the tide even when the initial separation is unknown. **One byte describing the tide is enough** to predict the normalized second return time $t_2/(2t_1)$ to within 0.001 across the specified range. Both $t_1$ and $t_2$ are measured from the first emission. Seven bits cannot guarantee that accuracy. The clock scale, the law and the first return time are shared inputs. A varying tide can give exactly the same two returns. [Finite encoder and decoder](radar.py)

There is also a result about the proposed law of gravity itself. We solved the same finite region first with a test clock and then with a known mass added. Subdividing it changed the predicted clock reading appreciably. Requiring the equations for two independently variable distances to come from one action also excludes the project's present sine and hyperbolic-sine response in its stated form. In the tested class this requirement selects the ordinary signed angles of discrete Einstein gravity. An independent physical derivation of the law that determines the tide would be a further simplification. [Two solves and the exact action test](field.md)

A material exchange and a specific nonlinear action now give both independent geometry equations. After matching the empty clock, their four-cell branch can support at most 0.003410 of mass in boundary units. The requested mass is 0.04. A separate exact root count excludes even the empty calibration on the regular eight-cell chart. [Action, both obstructions and the laboratory comparison](exchange_action.md)

The surviving signed-angle action now gives a shorter prediction. With the rods and empty reading fixed, a quadratic in the added mass gives the refined count within 0.000174 throughout the stated mass range. On the way to that result the sign of the clock shift reverses between 16 and 32 cells. The calculation bounds the effect of further time subdivisions and exhibits two different rod shapes with the same mean. [Boundary action, short rule and proof](blocking/README.md)

## The clock protocol

On one direction take the proper-time metric $ds^2=-c^2dt^2+a(t)^2d\chi^2$, with $a(0)=1$, $a'(0)=0$ and $a''=ka$. The home and mirror follow constant $\chi$ geodesics separated by $\Delta\chi=L$. Their spatial proper separation along a constant-$t$ slice is $a(t)L$, initially $L$. The home clock measures $t$ as its proper time. The relative acceleration at release is $kL$. The material input is the universal proper-time branch of the project's two-direction exchange clock. At rest its internal step is $\exp(-imhX)$ in the project units. Using that local phase count on these evolving worldlines and making the reflector follow the same metric are physical assumptions. The microscopic derivation to date covers a static radial branch. Reflection is instantaneous here. [Material clock and competing contact assignments](../../../gravity/material_universality/exchange_clock/README.md)

Write $C_k'=kS_k$, $S_k'=C_k$, with $C_k(0)=1$ and $S_k(0)=0$. Then $a=C_k$. In optical time $s=\int_0^t dt/a(t)$ light travels at constant coordinate speed. Returns occur at $s=u,2u$ with $u=2L/c$. Let $T$ invert the optical time. Define

$$
Y(q)=\sum_{j\ge0}\frac{q^j}{(2j+1)!},\qquad
I(q,y)=\int_0^y\frac{dv}{1-qv^2}.
$$

The exact forward map is $T(s)=s I(ks^2,Y(-ks^2))$. For the inverse problem let $t_1=T(u)$ and $t_2=T(2u)$, measured from the first emission. The addition formula gives $S_k(t_2/2)/C_k(t_2/2)=S_k(t_1)$. Integrating the inverse of $S_k/C_k$ expresses the observable entirely through the clock and the tide.

$$
R=\frac{t_2}{2t_1}=g(kt_1^2),\qquad g(q)=I(q,Y(q)).
$$

On $|q|\le1/4$, $g$ increases strictly. The first-order excess is $t_2-2t_1=k u^3+O(k^2u^5)$. For a one-metre starting distance and $|k|=10^{-27}$ s⁻² the leading excess is only $3.0\times10^{-52}$ s. The two immediate returns illustrate identifiability. The long duration of planetary tracking gives a very different sensitivity. [Dated Cassini experiment](../../../gravity/orbits/linear_tide/cassini/README.md)

## Why eight bits are sufficient and necessary

Choose a maximum first-return time $T_*$ and allow all constant tides with $|k|T_*^2\le1/4$. The encoder receives **only** $kT_*^2$, before the actual first-return time or mirror separation is chosen. It divides $[-1/4,1/4]$ into 256 equal bins and sends the bin number. Later the decoder uses the bin midpoint times $(t_1/T_*)^2$. The midpoint error in its dimensionless input is at most $1/1024$ for every $0<t_1\le T_*$. One code works for the entire range of mirror placements satisfying that first-return bound.

On this interval $0<Y\le21/20$, $0<Y'\le7/40$. These follow by bounding the absolute term ratios by $1/24$ and $1/40$ respectively, with the first term dominating each tail. Write $D=1-(21/20)^2/4$. Differentiation gives $g'(q)=Y'/(1-qY^2)+\int_0^Y v^2/(1-qv^2)^2\,dv$. It is positive, exceeds $1/10$ and is bounded above by $(7/40)/D+(21/20)^3/(3D^2)<0.977$. The midpoint's ratio error, including numerical enclosure, is below **0.000955**. The first-return count is treated as given here. The inverse routine can also take finite clock-reading intervals.

For the converse, set $t_1=T_*$. Every intermediate ratio between $g(-1/4)=0.8941059611\ldots$ and $g(1/4)=1.1556843400\ldots$ occurs for a suitable allowed tide and distance. Their width exceeds 0.26157. Even perfectly placed 128 readings with error radius 0.001 can cover at most 0.256. This is a worst-case lower bound for deterministic fixed-length messages, independent of how the tide is encoded. It concerns a dimensionless timing observable under the stated preparation.

The executable calculation uses 15 terms for $Y$, 51 for $I$, geometric remainder bounds and outward rounding on a rational grid. For the integral the discarded tail is at most $y|qy^2|^{51}/[103(1-|qy^2|)]$. Fifty bisections enclose the inverse on the stated branch. [Rational calculations](radar.py) · [Executable checks](../../../simulator/test_free_clock.py)

## What information two echoes can miss

A time-dependent tide can reproduce both returns exactly. Measure time in units of $u$ and prescribe $T(s)=s+\epsilon s^3(s-1)(s-2)$ on $0\le s\le2$. At both $\epsilon=0$ and $1/400$ the returns are 1 and 2, the initial scale is 1, and its initial rate is zero. Set $a(T(s))=T'(s)$. It stays positive since $|T'-1|\le200|\epsilon|$. Yet $a''(0)/a(0)=12\epsilon$, which is 0 in one history and 0.03 in the other. Thus even exact clocks leave a physical ambiguity when the incoming history is free.

Three orthogonal copies resolve more information. In a diagonal patch with constant axial rates $k_i$, their sum is the trace of the relative-acceleration tensor, $-c^2 R_{\hat0\hat0}$. Given that trace independently, two echo pairs and the third direction's first return predict its second. With zero trace, take $k_x=1/32$, $k_y=-1/80$ and first two optical round trips 1 and 2/3. Their recorded pairs are (1.0052494, 2.0430180) and (0.6660502, 1.3284223). A third first return of 0.7984048, using its full enclosed value, predicts 1.5873515. This is a kinematic test of the trace assumption. The other Einstein equations impose additional restrictions on a vacuum spacetime. The isotropic cases separately admit constant-curvature spacetimes with $\Lambda=3k/c^2$. [Third-axis calculation](radar.py) · [Earlier one-clock counterexample](../README.md#one-central-clock-two-possible-histories)

A weak, stationary field from positive external inverse-square masses has an especially short description at the centre of a source-free ball. Its tidal tensor is $G\sum m(3nn^T-I)/r^3$. Five components describe every directional projection there because it is symmetric and trace-free. For a symmetric acceleration difference at $\pm b$ along one axis, assume total exterior mass at most $M$, all at distances at least $R>b$. With $z=(b/R)^2$ the error in using the central projection for the finite-baseline gradient is bounded by

$$
\frac{GM}{R^3}z\left[\frac4{1-z}+\frac{2z}{(1-z)^2}\right].
$$

Expand each potential along the segment in Legendre polynomials. The symmetric difference keeps even orders, with coefficients $2jP_{2j}$ in the gradient. Bounding $|P_{2j}|\le1$ and summing the orders $j\ge2$ gives the displayed remainder. One exterior point mass on the measurement axis attains it. A uniform extra pull $-\lambda\mathbf r$ contributes exactly $-\lambda$ to every direction, regardless of spacing. That sixth number survives even a perfect five-component description of exterior inverse-square sources. A physical density, a vacuum volume term, or supplied boundary data have different implications for how it can change. [Finite radial force classification](../../../gravity/rotating_source/derivation.md#the-force-law-the-wheel-cannot-see) · [External mass bound and equality test](../../../simulator/test_free_clock.py)
