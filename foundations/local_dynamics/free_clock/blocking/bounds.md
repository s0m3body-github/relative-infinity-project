# How much a finer clock mesh can change the reading

Write $T(\lambda,\mu)$ for the curved boundary calculation and $T_N$ for the sum of the proper time lengths on a stationary flat mesh. The label $N$ counts layers. Each layer has four angular sectors. All quantities are in the boundary units of the [experiment](README.md). Equations (1) and (2) and the definitions of $A,H,K,D,J,S,F$ are in the [derivation](derivation.md).

## Domain and finite roots

Take $0.125\le\lambda\le0.135$. On the empty branch bound $|u|,|v|$ by $V=1.395$ and use $2.85\le s\le3.03$. At full load $\mu=1/25$ use $V=1.51$ and $3.08\le s\le3.27$. For a finite mesh require the endpoints to lie in the stated velocity interval, positive lengths $l_i\le h\le0.001$, first speed negative, last speed positive and squared radius 1 at each end. Require each layer shape and $x+r^2$ along each cut jump to lie in the indicated shape interval. These are inequalities on the finite solution. The eight narrower shape and velocity domains in the code cover successive mass bands of width 0.005. For the mass-family estimate use the corresponding band on the loaded mesh and the empty domain on the calibration mesh. Every statement concerns this regular real-angle branch. [Chart endpoints](certificate.py)

For each domain the residual of (1) at fixed $s$ is affine separately in $z=uv$, $\lambda$ and $\mu$. Endpoint signs at the corners enclose the root on $-0.002\le z\le V^2+0.002$. A finite cover by 48 shape intervals and 12 product intervals certifies $D,J>0$ and the coefficient bounds below. Thus the shape $S(z)$ is unique on this chart. At the rim solve the scalar equation at $z=s-1$, whose derivative is $J$. Its signs give $1<v_b\le V$. These existence checks precede the interval Newton contractions. [Chart and root proof](certificate.py)

The 16- and 32-cell roots have a separate finite proof. Its variables are all empty time edges and inner squared radii, one calibration coefficient, and all loaded edges and radii. Use the two arrays of time and radial equations and the empty clock condition. Enclose every entry of the Jacobian on the full box of radius $10^{-9}$ about a decimal witness. A dyadic approximate inverse $R$ gives $\|I-RJ\|_\infty<0.016755$ and $<0.221232$ respectively. In both boxes the centre defect plus the contraction times the radius is strictly smaller than the radius. The fixed-point theorem gives a unique root in each box. The endpoints of the loaded counts are [2.8778257885, 2.8778257966] and [2.8719507388, 2.8719507549]. All interior faces in these boxes avoid the causal transition values. This proves the change in sign even when the time-reflection constraint is lifted. [Jacobian and contraction](finite_roots.py) · [Witnesses](results/direct.json)

## Uniform error on stationary flat cells

All suprema in the following estimates are on the matching closed chart. Put $D_*=D(S(v^2),v^2)$ and similarly for $J_*$. Let $d_0,j_0$ be positive lower bounds for $D,J$, and $H_0,H_1$ upper bounds for $|H|,|H'|$. Set $P=2H_0/d_0<1$, $q=H_0/j_0<1/2$. Then $|S'|\le P$. On a layer $s=S(uv)$ the distance of its shape from the curved value at either endpoint speed is at most $PVh$. The complete cut equation gives $|w-v|\le q(l_i+l_{i+1})$. Summing makes the total size of the jumps at most $2qT_N$. Since the sum of all layer lengths and their signed cut jumps equals the difference between the two outer speeds,
$$
 T_N\le 2V/(1-2q).
$$
As $r$ traverses a cut, $|x+r^2-S(r^2)|\le B_s h$ where $B_s=PV+4(1+P)Vq$. This follows by starting at the incoming end and using $|r^2-v^2|\le2V|w-v|$.

Let $L=2V(\sup|D_s|P+2H_1)/d_0^2$. This bounds the speed derivative of $1/D_*$. The function $g=H(S(v^2))/D_*$ has derivative bounded by $L_g=2VH_1P/d_0+H_0L$. Telescope the exact primitive $\int F(v)dv$, $F=1-2g$, over every layer and every signed jump.

* On a layer its integral minus $l$ equals $-l[g(u)+g(v)]$ to error at most $L_g h l$. This is the endpoint trapezoid estimate from the Lipschitz bound.
* At a cut use $F=J_*/D_*$ and equation (2). The jump integral differs from $(l_i H_v+l_{i+1}H_w)/D_*(v)$ by at most $|w-v|h C_I$, with $C_I=\sup|J_s|B_s/d_0+2q\sup|J|L$. Replacing each $H$ by its curved endpoint value costs at most $H_1 PVh/d_0$ per unit of incident length. Transferring the second denominator to $D_*(w)$ costs at most $2qH_0Lh\,l_{i+1}$. The incident terms now cancel the interior trapezoid terms.
* The two unmatched endpoint terms cost at most $2h H_0/d_0$. At an outer rim $|S(v^2)-v^2-1|\le PVh$. Since $1-S'\ge1-P$ and $v_b>1$, $||v|-v_b|\le PVh/[(1-P)v_b]$. Moving the two integration endpoints costs at most $2(1+P)PVh/(1-P)$.

Combining gives $|T_N-T|\le C h$, with a finite choice of coefficient
$$
 C=\left\lceil
 2H_0/d_0+2(1+P)PV/(1-P)+\frac{2V}{1-2q}
 [L_g+2qC_I+2H_1PV/d_0+2qH_0 L]
 \right\rceil .
$$
It is 237 for the empty mesh and 101 at full load. Over the eight narrower mass bands the corresponding coefficients are 177, 90, 46, 20, 7, 5, 19, 63. This proof accepts unequal lengths and arbitrary placements of regular cuts in a stationary solution. [Rational constants](results/proof.json)

For existence along successive bisections at the two endpoint masses, the symmetric shooting branch also has a regular small-step construction. At the centre the derivative of the radial condition in the outgoing speed at $l=0$ is $-J(S(0),0)$. On the empty chart $-0.571849\le H\le-0.062270$ and at full load $0.021604\le H\le0.292353$. On both charts $J>0$. The two moment equations give a unique small jump $d=2lH/J+O(l^2)$. With derivatives taken in $r$ at fixed cut radius, the next length ratio is $1+d[J_r/(3J)-H_r/H]+O(d^2)$. These expansions, with their parameter derivatives, hold on a compact neighborhood of the regular solution. The implicit-function theorem applies since the first weighted cut integral at zero jump is $J/2$ and the second equation divides by a nonzero $H$.

For $n$ layers on the outgoing half, take initial length $k/n$, denote $y=nl$, and step in $j/n$. The two expansions give a first-order numerical approximation to $du/d(j/n)=y/F$, $dy/d(j/n)=y^2 L_0$, where $L_0=(2H/J)[J_r/(3J)-H_r/H]$ on the curved branch. Both scaled variables have local error $O(n^{-2})$ on that neighborhood, also for their first parameter derivatives. The elementary iteration $e_{j+1}\le(1+C/n)e_j+C/n^2$ gives uniform $O(n^{-1})$ error there. In the limiting system $y=k\exp(\int_0^u F L_0\,dr)$. The value of $k$ that reaches the rim after one unit of scaled time is $\int_0^{v_b} F(u)\exp(-\int_0^u F L_0\,dr)\,du>0$. The derivative of the rim radius with respect to $k$ is nonzero since $v_b>0$ and $F>0$. This gives nearby finite rim solutions for sufficiently large $n$. The positive empty calibration slope below gives the matched coefficients by the same argument. The result establishes a fine symmetric branch with $h=O(1/n)$. The finite error bounds use the largest *actual* proper edge. The exceptional $H=0$ straight solution has its own exact construction. [Exact subdivisions](derivation.md#when-any-straight-subdivision-is-exact)

## Empty calibration and a finite rule for every mass

Write $p=S'$, with partial derivatives at fixed $z$. Differentiating $S(v_b^2)-v_b^2=1$ gives
$$
 T_\lambda=S_{\lambda,b}/v_b-2\int_0^{v_b}p_\lambda\,dv .
$$
Divide $[0.125,0.135]$ into ten coefficient intervals and the velocity integral into 384 panels. Its empty slope is in [0.287848, 0.417887] and its full-load slope in [0.350923, 0.437284]. The empty count brackets the calibration at 0.12867 and 0.12868. The loaded count increases across the entire coefficient interval. Two further enclosed integrals give the full-load count in [2.8696670999, 2.8696714458]. In a matched flat calculation $|\lambda_N-\lambda_*|\le237h/\inf T_{\lambda,0}$. Propagating this shift into the loaded preparation gives **$462h$** at full load. Taking two meshes costs at most $462(h_1+h_2)$. A slope check over 64 mass and two coefficient intervals gives $|T_\lambda|\le1.024416$ throughout the family, yielding **$1021h$** with the corresponding mass-band shape chart. [Rational proof](proof.py)

The clock integrals use normalized panels $v=v_b t$. The midpoint error on each integrand average is bounded by $\sup|F''|(v_b/n)^2/24$. With $p=S'$, $q_2=S''$, $q_3=S'''$, implicit differentiation gives
$$
 D q_2=4H'p-D_s p^2,\quad
 D q_3=6H'q_2+6H''p^2-3D_s p q_2-D_{ss}p^3,\quad
 F''=-2q_2-4v^2 q_3.
$$
This avoids a division by the velocity at the central turning point. All shape contractions have a cap of 16 iterations and retain their enclosing interval at each step. Square roots use integer floors and ceilings. Angles use monotonicity and a half-angle or rationalized small-argument arctangent with the alternating-series remainder. The dyadic grid has 78 fractional bits. The certificate checks every divisor it uses. [Directed arithmetic](interval.py) · [Implicit derivatives and quadrature](certificate.py)

For the mass approximation use $t=25\mu$. The coefficients $1/100$ and $-1/80$ round the quadratic through the three computed clocks at $t=0,1/2,1$ (to multiples of $1/400$). Freeze this choice. Write $M=S_t=(8\pi/25)/D$, $M_2=S_{tt}=-D_s M^2/D$. Then $p_t=-M(D_s p-2H')/D$ and
$$
 Dp_{tt}=-(D_{ss}p-2H'')M^2-2D_s M p_t-M_2(D_s p-2H'),\qquad
 T_{tt}=M_{2,b}/v_b-\frac{M_b^2}{2v_b^3 F_b}-2\int_0^{v_b}p_{tt}\,dv .
$$
Enclose the clock at 65 equally spaced masses with 192 velocity panels at each node, letting the coefficient range over its whole calibration bracket. On each intermediate mass interval enclose $T_{tt}$ with 64 velocity panels. The error of linearly interpolating the difference between the clock and the frozen quadratic is at most $\sup|T_{tt}+1/40|/(8\cdot64^2)$. The largest node discrepancy is below 0.000166352 and the uniform error is at most **0.000173015**. The simpler rule advertised to readers rounds that error upward to 0.000174. For a finite regular calibrated mesh, add $1021h$. In particular, if $h\le8\times10^{-7}$, the quadratic predicts any of these finite clock readings within **0.001** across the whole mass interval.

An affine rule with worst-case error $E$ satisfies $2E\ge|T(1/2)-(T(0)+T(1))/2|$ at fixed calibration. The midpoint enclosure [2.8741298567, 2.8741555118] gives $E\ge0.001576736$. This lower bound permits the straight line to choose any intercept and slope. All enclosures describe model readings in the common boundary units. [Rounded two-term decoder](readout.py) · [Machine-readable proof](results/proof.json)
