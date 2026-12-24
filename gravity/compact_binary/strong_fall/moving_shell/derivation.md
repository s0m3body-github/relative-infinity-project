# What the coasting exchange permits

Measure time and length with the empty apparatus and use $c=G=1$ unless $g$ is shown explicitly. A clock at rest has rate $f=(2-u)/(2+u)$ in terms of its dimensionless local load $u$. Its ruler assigns proper length $dr/f$ and a radial flash travels at coordinate speed $f^2$. The isolated shell includes its wave energy, supports and matched external field. The initial solution is stationary, has no net spin or incoming radiation, and can coast as a whole. A passive central clock emits and receives one reflected pulse. [Previously calibrated exchange](../../../../foundations/local_dynamics/contact_clock/recoil/derivation.md) · [Material assumptions](protocol.md)

## Can motion supply the missing mass?

Use the established relative-velocity vertex $K_{ab}=2(U_a\cdot U_b)^2-1$ with four-velocities normalized to unit magnitude in the empty radar geometry. Under a common boost $K(U,U)=1$. Extending this invariance to *all* coasting terms is a physical assumption. The leading lunar calculation fixes only its first binding order.

Consider two parallel timelike worldlines with common velocity $\mathbf v$ and simultaneous laboratory separation $\mathbf d$, directed so that the retarded flight satisfies $|\mathbf d-\mathbf v t|^2=t^2$. Its positive root obeys

$$
t=\frac{d^2}{\sqrt{(\mathbf d\cdot\mathbf v)^2+(1-v^2)d^2}+\mathbf d\cdot\mathbf v},\qquad
\gamma[(1-v^2)t+\mathbf d\cdot\mathbf v]
=\sqrt{d^2+\gamma^2(\mathbf d\cdot\mathbf v)^2}=r_* .
$$

Here $r_*$ is their separation in their common rest state. Integrating a normalized null kernel $2\delta((X_a-X_b)^2)$ over the retarded source proper time gives $1/r_*$. A second null leg meeting at the same event gives a second rest separation in the denominator. The remaining rate per empty laboratory time is the single root proper-time factor $1/\gamma$. For example, a term proportional to $g^2m_am_bm_c$ has coasting rate proportional to $1/(\gamma r_{ab,*}r_{ac,*})$. Removing leaves in succession gives the same result for every finite tree of such stationary exchanges. The executable example checks both null conditions with unequal, nonparallel separations under three boosts. This calculation fixes how a settled term transforms. The response to switching a source on still requires a prescription for the field history. [Finite null contacts](shell.py) · [Fokker action precedent](https://arxiv.org/abs/gr-qc/0510002)

More generally, follow a closed stationary solution between two readings on the body. Under a common boost its elapsed proper time and scalar action agree with their rest values for those events. Eliminating cyclic internal wave phases at fixed occupation gives the reduced action $-W\,d\tau$, with $W$ the total stationary energy. At fixed laboratory shape a boost stretches its longitudinal rest separations by $\gamma$. Write $\mathcal D_e W$ for the derivative under this rest-shape stretch along the direction of motion. Expanding $-W(\mathrm{rest\ shape})/\gamma$ gives the directional inertial energy $M_e=W-\mathcal D_e W$. Relaxation of all allowed strains, or cancellation of the complete integrated stresses of a steady isolated body, gives $\mathcal D_e W=0$. Thus for the complete solution

$$
L_{\rm coast}=-W\sqrt{1-v^2},\qquad \mathbf P=\gamma W\mathbf v,\qquad
E_{\rm lab}=\gamma W,\qquad M=W .
$$

This holds at second binding order and every higher order admitted by such a completion. In ordinary units $Mc^2=W$. The statement also follows from the transformation of conserved four-momentum. Including the support is essential. For a cut through the old quadratic monopole at $r=B$, the tail holds $q^2/(2B)$ of energy. Its integrated stress is $-q^2\delta^{ij}/(6B)$, by the angular average of the radial gradient stress. The complementary stationary interior carries the opposite integral. A clamped boundary changes the momentum budget. [Closed-body theorem and its hypotheses](https://arxiv.org/abs/1808.09320) · [Earlier weak support calculation](../../../../foundations/local_dynamics/contact_clock/recoil/derivation.md#inertia-of-a-closed-body)

The original absolute-load work and reciprocal rate require $q-W=q^3/(4R^2)$ for a single shell at matched boundary. The coasting theorem gives $M-W=0$, so this class of kinetic completions cannot supply that correction. An additional physical rest direction would change the conclusion. For example, the scalar $(U_i\cdot N)^2-1$ for an externally specified unit timelike $N$ vanishes for a body at rest relative to $N$. An added term $+\lambda\sum_i\int d\tau_i\,q_i u_i^2[(U_i\cdot N)^2-1]/8$ on the stationary profile gives $\Delta M=\lambda\sum_i q_i u_i^2/4$ at low speed. This illustrates precisely which symmetry would have to be given up and which new strength would need an independent measurement. The old relative-motion action supplies no such strength. [Original mass identity and pulsar target](../derivation.md#whole-energy-inertia-and-the-pulsar)

## The same piece of matter in both fields

Let two counterpropagating waves have fixed total occupation in a guide supported by tension. Absorb the circumference factor into $J,T$. The proper rest energy is $E(\ell)=J/\ell+T\ell$ for $\ell=R/f$. Set $J=1331/360$, $T=79/1000$ in the synthetic example. Turn off gravity with those material parameters fixed. The relaxed radius is $R_0=\sqrt{J/T}$ and the central clock counts $2R_0$ for an out-and-back pulse. With gravity the clock counts $2R/f$. This is a fixed-material empty-gravity calibration. Replacing the shell by a mirror held at a prescribed coordinate location would change the experiment.

For the original field, after eliminating empty exterior links, the complete stationary work is

$$
W(R,u)=Ru^2/2+J f(u)^2/R+TR .
$$

Vary $R$ and $u$ independently at fixed $J,T$. The equations are $u^2/2+T=Jf^2/R^2$ and $Ru=-2Jff'/R=q$. Both hold exactly for $R=5,u=1/5,f=9/11,q=1$. The field, wave and tension energies are $1/10,99/200,79/200$. The radial curvature is positive and the Hessian determinant is $57/500$. This stable shell has $M=W=99/100$. At $v=3/5$ its momentum is $297/400$ and laboratory energy $99/80$. Universal free fall would require $M=1$ here. The normalized echo is exactly $\sqrt{79/99}$.

## When neighbours compare the two rates

Retain the same material clock. Assign a calibrated link of conductance $C$ the following positive work by averaging forward and reverse count ratios and subtracting the equal-rate cost.

$$
F_{ij}= C\,h(f_i,f_j),\qquad
h(a,b)=\tfrac12(a/b+b/a-2)=\frac{(a-b)^2}{2ab} .
$$

This choice is rational for rational rates. It is reciprocal, has unit weak-field normalization and is unchanged when both rates are multiplied by the same number. The old work $C(u_i-u_j)^2/2$ generally changes under $u_i\mapsto (u_i+w)/(1+u_iw/4)$, even though this multiplies both rates by $f(w)$. The two experiments below distinguish these actions with all material inputs fixed. Equal weighting of the two ratios is a proposed law. Reciprocity and weak normalization alone allow other costs.

Let $b$ be the rate at the external reference, with a matched monopole terminal. Conductances between spherical nodes are $C_{ij}=(1/r_i-1/r_j)^{-1}$ and $C_{\rm term}=r_N$. Change every coordinate radius and every rate by the same factor $b$ starting from boundary rate one. All proper material dimensions and occupations are preserved. Each conductance scales by $b$ and each link ratio is preserved. The same holds for any homologous finite network with degree-one conductances and material depending only on its proper shape and conserved internal data. The full stationary functional, including each $f_i E_i$, scales by $b$. This invertible map carries stationary solutions to stationary solutions on the same branch. Consequently

$$
W_{\rm stat}(b)=b W_{\rm stat}(1),\qquad
Q_{\rm passive}=-\left.\frac{dW_{\rm stat}}{du_B}\right|_{u_B=0}=W_{\rm stat}(1).
$$

Here $-db/du_B=1$ at the empty calibration. Varying the log rate at each node gives difference of the incoming and outgoing link fluxes. Summing the node equations gives the external monopole $Q_{\rm active}=b\,dW_{\rm stat}/db$. Thus at the reference $b=1$ the active charge, passive response and coasting inertia are equal on **every finite matched mesh**. At a shared non-unit background the common conversion between boundary load, rate and units cancels in a differential fall. A fixed coordinate boundary under scaling, an imposed external rest direction or a source with extra unaccounted stress changes the argument. Three nested layers with $E_i=B_i+K_i/V_i$ provide a rational check of *each* radius and load equation at three boundary calibrations, keeping every material constant positive and fixed. [Layer variations and flux](shell.py) · [Implementation checks](../../../../simulator/test_moving_shell.py)

## Finite field, material equilibrium and return count

For radial vacuum links use the fractions $p_j=R/C_j>0$, summing to one including the terminal. Put $x=q/R$, $z=-\log f$. Holding the vacuum flux fixed gives a positive drop $\Delta z_j=\operatorname{asinh}(p_j x)$. The field work per radius and the stationarity conditions reduce to

$$
H_p=\sum_j\frac{p_j x^2}{1+\sqrt{1+(p_jx)^2}},\quad
f=\prod_j\frac{1}{\sqrt{1+(p_jx)^2}+p_jx},\quad
\frac{dH_p}{dz}=x ,
$$

$$
W=R H_p+J f^2/R+TR,\qquad
J f^2/R^2=T+H_p,\qquad
R x=2J f^2/R .
$$

Variation in $R$ holds the exterior fractions fixed. Empty subdivisions use homologous radii as the shell relaxes. On each solution $x/2-H_p=T$, $R=f\sqrt{2J/x}$ and $W=Rx=q$. The normalized clock count is $e_p=\sqrt{2T/x}$. On $0<x<1/2$ the derivative of $x/2-H_p$ is $1/2-\sum_j p_j x/\sqrt{1+(p_jx)^2}>0$. Minimizing over radius first gives $2f\sqrt{J(T+H_p)}$, whose second derivative in $z$ is positive at that root. The empty calibration selects this stable weak branch as gravity increases. Compact stationary branches need a separate stability analysis.

If every $p_j\le1/n$, each denominator in $H_p$ is at most $1+\sqrt{1+(x/n)^2}$ and at least two. Thus $H_n\le H_p\le x^2/2$, where $n$ equal drops attain the lower bound. Splitting any link increases $H_p$ at fixed $x$. This shifts the solved load upwards and the count downwards. With $T<1/8$ the weak root lies between $x_n$ and $x_*$, giving

$$
x_n=\frac{2(2T-T^2/n^2)}{1-T/n^2+\sqrt{1-8T+4T^2/n^2}},\quad
x_*=\tfrac12(1-\sqrt{1-8T}),\qquad
\sqrt{2T/x_*}\le e_p\le\sqrt{2T/x_n}.
$$

Both ends are sharp as bounds on finite subdivisions. Equal drops attain the upper end and arbitrarily fine *finite* drops approach the lower end. This bounds a changed, re-equilibrated material reading. At $n=38$ the full allowance is $0.973120$ ppm of the empty round trip, while at $n=37$ it is $1.026431$ ppm rounded upwards. No assumption about a smallest physical cell is needed.

For an arbitrary positive rational clock tolerance, the count $e_n$ is the upper root of $P_n(e)=e^4-e^2+2T-T(1-e^2)^2/(2n^2)$ and $e_*$ solves $P_\infty(e)=e^4-e^2+2T=0$. Both are strictly increasing polynomials on $[4/5,\infty)$ at this $T$. Test the sign of $P_n(e_*+\epsilon)$ with rational bisection. The square $e_*^2$ is quadratic since $1-8T=46/125$ is nonsquare. Its norm $2T=79/500$ is nonsquare, so $e_*$ has degree four. Division of $P_n(e+\epsilon)$ by its minimal quartic leaves a nonzero cubic coefficient $4(1-T/(2n^2))\epsilon$. Equality cannot stall the sign test. Doubling $n$ then bisecting terminates by convergence. At $10^{-12}$ of the empty count, 37,487 equal links suffice and 37,486 fall short. [Outward rational calculations and thresholds](results/shell.json)

## Which second-order coefficient changed?

Restore $g$ as a bookkeeping factor dividing the field work. Write $Q$ for gravitational mass, so the exterior length is $q=gQ$. Match material parameters before comparing the two predictions. In zero gravity $m_0=2\sqrt{JT}$ and $s=gm_0/R_0=2gT$. In the absolute-load law the two variations give

$$
s=u-u^2-u^3/4,\qquad Q/m_0=f\sqrt{\frac{u}{s(1-u^2/4)}},\qquad M=Q(1-u^2/4).
$$

Substitution of $u=s+s^2+9s^3/4+O(s^4)$ gives $Q/m_0=1-s/2+s^2/8+O(s^3)$ and $M/m_0=1-s/2-s^2/8+O(s^3)$. For the ratio link $s=x-2H_p=x-x^2+O(x^4)$, $x=s+s^2+2s^3+O(s^4)$ and $f=1-x+x^2/2+O(x^3)$. Therefore, on every fixed partition,

$$
Q/m_0=M/m_0=f\sqrt{x/s}=1-s/2-s^2/8+O(s^3).
$$

The same piece of matter has the same inertial expansion through second order in both laws. Changing the link changes its active gravitational charge by $-m_0s^2/4+O(s^3)$. This identifies how the new work removes the discrepancy. Finite tests solve both actions at the same three bare compactnesses after removing the unit and linear terms. [Matched-material evaluation](shell.py)

## Exact subdivision and a spherical ray

More general ratio-only link work can be written $C\Phi(\Delta z)$. Suppose the equilibrium flux and the end-to-end drop must be exactly unchanged on *every* subdivision with the same total series resistance. For a strictly convex normalized differentiable work write $D=(\Phi')^{-1}$. In series $D(a+b)=D(a)+D(b)$ for positive $a,b$. The calibrated slope at zero fixes $D(a)=a$ by subdivision into equal small pieces. With zero equal-rate cost this selects $\Phi(z)=z^2/2$. It gives $z=q/r$ and $f=e^{-q/r}$ exactly with a single matched terminal. The rational forward/reverse law approaches the same response with the bound above. This static optical geometry is the previously studied exponential metric. The finite work and the operational error bound are the contributions here. [Exponential metric and photon orbit](https://doi.org/10.1103/PhysRevD.98.084048)

For the selected work $H=x^2/2$, the two equilibrium equations above give $2T=x(1-x)$ and $e^2=1-x$ on the stable branch. The normalized reading for one terminal therefore requires only two square roots,
$$
e=\sqrt{\frac{1+\sqrt{1-8T}}{2}}.
$$

This one-link prediction equals the sharp lower count of the rational work on all finite meshes. The two local costs give distinct readings on a prescribed coarse physical link. With a numerical subdivision and exact independence of the choice of cells, the log-ratio cost gives the same answer for all of them. A rational witness uses rates $(4/5)^6,(4/5)^4,1$ at the inner, middle and outer nodes and conductances $15,15/2$. Removing the middle node gives conductance 5. The work adds and the conjugate flux agrees on both sides. To enclose the clock for any requested rational width $\epsilon>0$, round each square root outwards on a grid with denominator $\lceil4/\epsilon\rceil$. The outer radicand is at least $1/2$, so the propagated inner interval adds at most one more grid step to the two outer rounding steps. Integer square roots finish the calculation. [One-terminal evaluation](shell.py) · [Clock enclosure to 36 decimal places of tolerance](results/shell.json)

For a dark nonrotating sphere use one exterior mesh from the weak mass calibration to an inner edge $x=q/r\ge1$. Interpolate $z$ linearly in $x$ on each empty resistance interval with width $h_j$. Its slope is $m_j=\operatorname{asinh}(h_j)/h_j$, between $1-h_j^2/6$ and one by integration of $(1+t^2)^{-1/2}$. The critical impact parameter is $b_{\rm ray}/q=\min_{x>0} e^{2z(x)}/x$ over the available exterior. If $h_j\le h$, the exponential lower bound gives $2e(1-h^2/6)$, and evaluation at $x=1/2$ gives the upper bound $2e$. The weak orbital monopole from the asymptotic force is $q_{\rm weak}=m_0q$ with $m_0$ the slope in the first interval of width at most $k$. The predicted excess $\delta$ relative to the Schwarzschild critical curve at that mass obeys

$$
\frac{2e}{3\sqrt3}(1-h^2/6)\ \le\ 1+\delta\ \le\
\frac{2e}{3\sqrt3}\,\frac{1}{1-k^2/6}.
$$

At $h=1/8,k=10^{-3}$ the excess lies between **+4.35425% and +4.62674%**, rounded outwards. These are numerical resolution choices. Equal intervals have a common slope and its factor cancels exactly against the weak mass calibration. A graded mesh provides an explicit different answer within the bound. Applying the result to an astronomical image requires an emission model, and applying it to a rotating source requires its exterior solution. [Radio and stellar measurements](observations.md)
