# How much intervention does prediction require?

**25 December 2026 UTC.** [Protocol](inference-forecast.md) · [Separate proof](resolution-review.md) · [Original information criterion](information.md)

## A decision before choosing a pulse

Fix a set of possible initial preparations and interaction laws, an allowed family of interventions $a$, a deadline $T$ for the reading, and a later prediction horizon $H$. A reproducible copy permits measuring one trajectory to predict a different one. For a single system include the change of state due to the intervention in the future target. Without this distinction the question is ill posed.

Let $G_a(s)$ be the vector of readings through $T$ with independent closed coordinate error bounds $\epsilon_i$. Put $s\sim_a s'$ when every coordinate differs by at most $2\epsilon_i$. This is overlap of possible records, which need not be transitive. Let $s\#_H s'$ mean that at least one target through $H$ differs by more than twice its allowed error.

**Zero additional bits are sufficient exactly when no pair satisfies both relations.** If the records can coincide, the decoder has to cover both futures with one output. Conversely, for each record take the coordinate midpoints of the target ranges over the compatible set. This works even if many states remain unidentified. With shared correlated calibration errors, replace the coordinate test by actual intersection of the possible record sets. For nonzero bit allowances apply the [label bound](information.md) separately to every compatible set.

This gives an optimization problem. For admissible interventions with worst-case disturbance at most $D_0$ and acquisition time at most $T$, take the infimum of their worst-case absolute system work subject to the label bound being at most $B$. The cost may be infinite if the allowed inputs never separate a conflicting pair, or zero if a passive record already suffices. For a deterministic sequence of measurements selected from past readings, the same statement applies at each possible terminal record, including the actual interventions. A system with an inaccurate copy, uncertain law, drifting gain or limited bandwidth needs these in its feasible set.

## What the two quadratures recover

For known current and nonzero coupling the slope in units of $2\lambda J$ is $-ph+i p^2$. The imaginary slope alone distinguishes $M+1$ occupations on the grid $p=k/M$, but merges both branches at every interior occupation. Its smallest nonzero gap is $1/M^2$. The two slopes distinguish $2M$ preparations. At $M=8$ this is nine versus sixteen labels, both requiring four fixed-length bits. These counts describe the distinguishable classes of the **ideal slope**. They neither count independent experiments nor guarantee the same degeneracies at finite time.

For a signed current and unknown nonzero coupling, write the raw slope as $x+i y$. If $p>0$, then
$$
p=\frac{y^2}{x^2+y^2},\qquad h=-\frac{xy}{x^2+y^2},\qquad
\lambda=\frac{y}{2Jp^2}.
$$
Direction determines the state when both channel gains and their relative phase are calibrated. The common gain still matters for the coupling. The inverse becomes ill-conditioned as the signal approaches zero. At $p=1$ the exact branch is unique. The registered estimator abstains conservatively near a vanishing real slope. A vanishing interaction and an unoccupied second component are indistinguishable by this family of common rotations. The [earlier derivation](pulse-review.md) and the research brief both motivate this inverse. Joint identification of states and parameters has a substantial [prior literature](https://doi.org/10.1371/journal.pcbi.1005153). The specific receiver, failure conditions and transfer test are the claims under study.

A useful extension follows algebraically. If the preparer can also multiply the difference port by $-1$, then $p$ becomes $1-p$. Use calibrated signed currents and write $Y_i=\operatorname{Im}\dot Z_i/(2J_i)$ for the original and flipped copies. For $\lambda>0$ the two values are $\lambda p^2$ and $\lambda(1-p)^2$. Hence
$$
\sqrt{\lambda}=\sqrt{Y_0}+\sqrt{Y_1},\qquad p=\frac{\sqrt{Y_0}}{\sqrt{Y_0}+\sqrt{Y_1}} .
$$
This distinguishes a missing interaction from an empty component even at the endpoints. For a third copy rotated by $-i$ in the difference port the phase slope gives $Y_2=\lambda(1/2+h)^2$, hence $h=\sqrt{Y_2/\lambda}-1/2$. This trades coherent amplitude measurement for reproducible controlled preparations. It was **not** used by the blind estimator. If $\lambda=0$ there is no recovery of $p$ by these slopes. Bounds follow by monotonic interval evaluation with nonnegative $Y_i$ and a strictly positive lower bound for the sum of roots.

## A sharp resolution scale

For $M\ge2$ include zero, unit occupation and both signs of each interior occupation. The minimum maximum-norm distance is $d_M=\sqrt{M-1}/M^2$ in slope units. The [proof](resolution-review.md) treats the zero-occupation calibration as a possible unknown and gives a different answer if one excludes it. With common error $\epsilon$ per quadrature of the final contrast the true error ceiling is half the minimum distance, **strictly**. For fixed $M$, fixed nonzero $\lambda J$ and smooth response at release, the infimum of resolving times satisfies
$$
T_\epsilon\sim \frac{\epsilon}{|\lambda J|d_M},\qquad \epsilon\downarrow0.
$$
Indeed, for each state let the remainder have max norm at most $K t^2$ throughout a common short interval. The error ceiling is then within $K t^2$ of $|\lambda J|d_M t$ by the triangle inequality and minimization. This also excludes earlier resolution whenever the upper bound stays below the error. A certified finite-time threshold needs a bound on $K$ or another enclosure. The expansion at fixed $M$ does not justify an unbounded increase of $M$ at fixed noise. The leading factor grows as $M^{3/2}$. The first pair lost is zero versus either sign at $1/M$, with possible higher-order splitting.

At $M=8$ the coefficient is $64/\sqrt{7}$, about 24.19. Write $n_0=|W(0)|^2$. For a fixed short reading time $T$ and $0<|b|<\pi/4$ the infimum angle in the **linear response in time** is
$$
b_*=\tfrac12\arcsin\!\left[\frac{\epsilon}{2 n_0|\lambda|T d_M}\right].
$$
Strict identification requires a larger angle. If the argument is at least one there is no admissible angle at this order. A dark port invalidates the log reading. The estimator uses a different two-time protocol, whose slope noise may be as large as $5\epsilon/T$ per quadrature.

## A conditional physical price

Let $Q=\int\rho\,dx$ and let $D^2$ be the integrated squared change of the four fields immediately after the pulse. For a uniform rotation $D^2/Q=4\sin^2(b/2)$ and the canonical momentum transfer is zero even though a directional current appears. With $C=\cos(0.85)$, the [Hamiltonian calculation](resolution-review.md) gives
$$
|W_{\rm sys}|\ge 2CQ\sin^2 b .
$$
Here work is final minus initial field Hamiltonian and is **negative** for the pulses considered. This is energy leaving the wave in this idealization. A uniform pulse that resolves every state in the leading response must exceed the values of both lower bounds at $b_*$. More generally a remainder budget $K T^2$ uniform over allowed pulses gives the necessary version with $\epsilon$ replaced by $\max(0,\epsilon-K T^2)$. This correction may make the lower bound zero. It does not assert an energy price per bit.

For a localized rotation use $D^2=\int 4\sin^2(b(x)/2)\rho(x)\,dx$. The principal transport speeds are $+1,-1$ and the remaining couplings are local. Along each characteristic two smooth solutions with the same data in the backward cone differ by at most a local Lipschitz constant times the integral of the prior sup difference. Grönwall's inequality gives identical readings at the origin through $T$ if the two pulses agree on $[-T,T]$. A finite aperture of radius $r$ instead needs $[-T-r,T+r]$ for this guarantee. A smooth tapered copy therefore confines the field change and work while giving the same record. Its momentum transfer can be nonzero. At fixed centre angle, the ideal instantaneous derivative permits a sequence with $D^2, |W_{\rm sys}|\to0$ and increasing spatial bandwidth. This limit does not hold a finite reading time, resolution and bandwidth fixed. A slope constraint on $b(x)$ restores a positive bound as shown in the separate proof.

For profiles constrained to equal the central angle on the entire cone and otherwise free, the exact infimum of $D^2$ at that angle equals $4\sin^2(b/2)\int_{-T}^T\rho\,dx$. The integrand is nonnegative, and arbitrarily thin smooth tapers approach equality. This is a sufficient family for matching the full time record. There may be cheaper profiles matching just its final contrast. No model of the actuator, preparation of copies, readout work, bandwidth or heat recovery has been established.
