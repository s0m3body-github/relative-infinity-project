# How much calibration information can waiting replace?

**Relative Infinity™ · 25 December 2026 · [Findings](cost.md) · [State theorem](cost-math.md) · [Checks and limitations](cost-runs.md)**

The prediction horizon $H$ counts future writes. The duration $T$ below measures how long the calibration apparatus has interacted **before** the prediction starts. It is measured by displacement of a free, unit-mass marker with unit speed in the prepared laboratory frame. Add kinetic energy $1/2$ and momentum one for this clock. Endpoint inspection and simultaneous access to the records remain ideal.

## Two exits and a critical orbit

Use $r=x_{\rm probe}-x_{\rm incoming}$, equal unit masses, reduced mass $1/2$ and a sampled gain $s$. After the complete loading contact the second mode has population $\sin^2(\pi s/6)$. During a barrier encounter this population is constant. The conserved relative energy is

$$
\frac{\dot r^2}{4}+A(s)\cos^2(\pi r/2)=\frac{v^2}{4},\qquad
A(s)=\frac23\sin^2(\pi s/6),\qquad |r|\le1.
$$

Outside the contact the potential vanishes. At entry $r=1$, $\dot r=-v$. The probe velocity is $(v+\dot r)/2$. For a threshold gain $g$ set $v=2\sqrt{A(g)}$ and $m=A(s)/A(g)$. Passage leaves the probe at rest. Reflection transfers the incoming velocity to it.

Put $x=\pi(1-r)/2$ on the incoming branch. With $\lambda(g)=\pi v/2=\pi\sqrt{A(g)}$,

$$
\dot x=\lambda(g)\sqrt{1-m\sin^2 x}.
$$

For passage integrate from zero to $\pi$. For reflection integrate to $\arcsin(1/\sqrt m)$ and back, substituting $\sin y=\sqrt m\sin x$. If $\mathcal K(m)=\int_0^{\pi/2}(1-m\sin^2 y)^{-1/2}\,dy$, the times are

$$
T_{\rm sep}=\frac{2}{\lambda(g)}
\begin{cases}
\mathcal K(m) &m<1,\\
m^{-1/2}\mathcal K(1/m)&m>1 .
\end{cases}
$$

The [NIST expansion](https://dlmf.nist.gov/19.12) uses modulus $k$ with $k^2=m$. Its leading logarithm is $\mathcal K(m)=\ln(4/\sqrt{1-m})+o(1)$ as $m$ increases to one. The derivative $A'(g)=(\pi/9)\sin(\pi g/3)$ is positive and bounded away from zero throughout the operating range. Both exits therefore have

$$
T_{\rm sep}=\lambda(g)^{-1}\ln(1/|s-g|)+O(1).
$$

The bounded remainder is uniform for $g\in[0.99,1.01]$, $s\in[0.98,1.02]$ off equality. The same coefficient follows by linearizing $\ddot r=\pi A\sin(\pi r)$ at zero. At equality $\tan(\pi r/4)=e^{-\lambda(g)T}$. The probe approaches $v/2$ and never separates. The free-space displacement of the centre of mass continues to change even at this limit.

For the [early-reading calculation](supplement.py) use the Jacobi functions obtained by inverting the same integrals. Until separation $-\dot r/v$ is $\operatorname{dn}(\lambda T\mid m)$ for passage and $\operatorname{cn}(\sqrt m\,\lambda T\mid 1/m)$ for reflection. Continue by the outgoing free velocities once the relevant edge has been reached.

## What a bounded-error measurement must resolve

For a fixed receiver suppose the complete accessible vector obeys
$\|R_T(s)-R_T(s')\|_\infty\le C e^{\Lambda T}|s-s'|$.
Let two true gains requiring different answers differ by $\Delta$. The sampled gain may change by any amount up to $\delta$ in either direction. Output error fills a closed box of radius $\eta$ independently in every coordinate. With no other information, a necessary condition is

$$
2\delta+(2\eta/C)e^{-\Lambda T}<\Delta.
$$

Indeed the two closest samples can coincide or be only $\Delta-2\delta$ apart. Outputs at distance at most $2\eta$ admit a common observation. This is a necessary separation test. Correlated errors, an inaccessible error direction or an auxiliary timing signal could change the problem.

Here one can derive $C$ and $\Lambda$. Extend $\sin(\pi r)$ by zero beyond contact. It is globally $\pi$-Lipschitz. For a common threshold, incident state and entry time, two trajectories with samples in an interval $J$ obey

$$
|\Delta\ddot r|\le\Lambda^2|\Delta r|+(\pi^2/9)|s-s'|,
\qquad \Lambda=\pi\sqrt{\max_{u\in J}A(u)} .
$$

Starting with zero differences, integrate twice and iterate the positive integral inequality, or compare with the solution of $y''=\Lambda^2 y+(\pi^2/9)|s-s'|$ with zero initial data. This bounds the velocity difference of the probe by

$$
\frac{\pi^2}{18\Lambda}\sinh(\Lambda T)|s-s'|
\le\frac{\pi^2}{36\Lambda}e^{\Lambda T}|s-s'|.
$$

The sup norm over any number of such probes has the same bound. The common entry conditions hold because loading a real probe has zero reciprocal force on the writer and probe. This estimate concerns velocities. Measuring the writer's initial action exactly would supply a different input.

## A bank with a matching deadline

Use the [rational catalogue](cost-math.md) of $K_Q$ distinct gains $w_i$ in increasing order with $H=3Q$. Write $\Delta_Q$ for the least gap. The determinant of distinct reduced fractions has absolute value at least one, so $\Delta_Q\ge18/Q^2$. Packing $\Theta(Q^2)$ gains in the fixed interval gives the reverse order. Thus $\Delta_Q=\Theta(Q^{-2})$.

Use all $K_Q-1$ midpoint thresholds, the [registered simultaneous geometry](deadline-protocol.md) and a single sample with $|s-w_i|\le\Delta_Q/4$. Each threshold has margin at least $\Delta_Q/4$. After separation, probe speeds are either zero or at least $2\sqrt{A(0.99)}>0.8$. Even an error of 0.1 in each velocity leaves a reliable prefix code with the 0.4 test. With $\lambda_0=\lambda(0.99)$ the latest separation is at most $(2/\lambda_0)\ln Q+O(1)$ after entry. For each station the slowest allowed samples are the inward extrema at its two adjacent gains. This follows by increasing $m$ towards one from below or decreasing it towards one from above in the two integral formulas.

**Sharpness at the slow end.** Consider the fractions

$$
\frac{6+11j}{109+200j},\qquad
200(6+11j)-11(109+200j)=1 .
$$

Take the last two denominators at most $Q$. Both are $Q-O(1)$ and the corresponding gains are $0.99+O(1/Q)$. Their gap is $18/(qq')$. They are adjacent for large $Q$ since any intervening reduced denominator must be at least $q+q'$ by the determinant-one property. Indeed the intermediate numerator-denominator vector is a positive integer combination of the two bounding vectors. The midpoint probe therefore has a sample at distance $\Theta(Q^{-2})$ and rate $\lambda_0+O(1/Q)$. This gives the matching lower bound for separation.

Even a decoder exploiting **unfinished** velocities needs this leading time at fixed noise 0.1. Use the same two true inputs with exact samples, allowed by the error model. Apply the velocity inequality on their small interval with $\Lambda=\lambda_0+O(1/Q)$. Distinguishability requires $2\eta<C e^{\Lambda T}O(Q^{-2})$. Consequently the earliest guaranteed deadline with no supplementary information, and separately the worst separation time, both satisfy

$$
\boxed{T_Q=(2/\lambda_0)\ln Q+O(1).}
$$

Their finite values may differ. Add ten for travel from initialization to contact. This construction spends $\Theta(Q^2)$ probes and moving masses, precise independent threshold speeds and positions and a contact graph permitting co-located stations without unwanted interactions. It produces a distributed velocity record. Routing the record to a single observer, manufacture, synchronization, reset and the prediction itself are outside this time.

## A joint bound when early readings are supplemented

Now allow $0\le\delta\le0.01$ independently of $Q$. Let $S(Q,T,\delta)$ be the least alphabet of **one extra symbol** from an ideal encoder with access to the true gain. It cannot see the noisy readings. A decoder gets that symbol and the early velocity vector with arbitrary errors of at most 0.1. It must initialize the predictor for any stop through $3Q$. Every catalogue gain needs a distinct prediction string. After initialization there are no further observations.

**Claim under these assumptions.** With constants independent of $T,\delta,Q$ for large $Q$,

$$
\boxed{S(Q,T,\delta)=\Theta\!\left(1+Q^2[\delta+e^{-\lambda_0T}]\right).}
$$

Thus $\lceil\log_2 S\rceil$ extra fixed-length bits suffice and are necessary. The [state theorem](cost-math.md) still charges $M_Q$ shared predictive states. The extra symbol measures missing initialization information. Its physical production would need a separate model.

### Upper bound by a rank code

Put $r=e^{-\lambda_0T}$. A uniform constant $B$ exists such that distance greater than $Br$ from a threshold guarantees separation by $T$, by the uniform upper estimate above. Consider any two catalogue gains at distance $d$. Bracket their midpoint by consecutive catalogue gains between them. The corresponding probe threshold lies in the middle half of their interval, even if the midpoint is itself a catalogue gain. If $d>4(\delta+Br)$, the allowed samples are on opposite sides and each clears the threshold by more than $Br$. Their velocity boxes are disjoint.

Thus confusable gains differ in rank by at most $4Q^2(\delta+Br)/18$. Send the rank modulo one more than the integer part of this bound, or send the rank itself if cheaper. Equal symbols and equal records force the same gain. No monotonicity of the early velocities was used.

### Lower bound by common records

A single sample can cover all gains in a subinterval of length $2\delta$. Partitioning the domain into such pieces and applying the pigeonhole principle forces $\Omega(Q^2\delta)$ symbols for positive $\delta$. At least one symbol is always needed.

For the time term take exact samples. If $r<Q^{-2}$ the constant bound suffices. Otherwise $T\le 2\ln Q/\lambda_0$. On a gain set lying within $r+1/Q$ of 0.99, use the sensitivity estimate with $\Lambda\le\lambda_0+C_1(r+1/Q)$. Both $rT$ and $T/Q$ are bounded. Hence any such set of diameter at most $a r$ has velocity diameter at most $C_2 a$ for a uniform $C_2$. Choose a fixed small $a>0$ making this less than 0.2, with $a<0.01$. All its closed error boxes share a single point by taking coordinate midranges. Every gain in that set must receive a different supplementary symbol.

It remains to put $\Omega(Q^2r)$ distinct gains into such a set. A global density estimate alone would miss the short scales near 0.99. Use the determinant-one parametrization

$$
(p,q)=t(6,109)+j(11,200),\qquad
18p/q-0.99=18t/(200q).
$$

* If $a Qr\ge1$, take $1\le t\le L=\lfloor aQr\rfloor$ and all integer $j$ with $Q/2<q\le Q$. The gains are within $0.18ar$ of 0.99. For each $t$ the interval for $j$ has length $Q/400$. The determinant condition gives $\gcd(p,q)=\gcd(t,j)$. Of $LQ/400+O(L)$ pairs, at most $(LQ/400)\sum_{d\ge2}d^{-2}+O(L\log(2L))$ have both entries divisible by some $d\ge2$, by counting multiples up to $L$. A positive fraction survive, uniformly even for bounded $L$.
* If $aQr<1$, use just $t=1$. There are order $Q$ choices with $Q/2<q\le Q$, all within $0.18/Q$ of the endpoint. Consecutive gains in this list differ by at most $72/Q^2$. Take as many consecutive choices as fit within diameter $ar$, at least the smaller of the list length and $1+\lfloor arQ^2/72\rfloor$. Since $Q^2r<Q/a$, this is still $\Omega(Q^2r)$.

The maximum of the three necessary lower bounds is at least one third of their sum. That proves the joint claim.

A finite positive sampling floor eventually dominates waiting. At $\delta\ge\Delta_Q/2$ two true gains admit identical calibrated physical inputs. With no supplement an exact guarantee is impossible. In the gain continuum the analogous obstruction occurs at every positive radius as soon as the permitted horizon includes a decision boundary. These conclusions concern this observation and intervention model. Other physical channels need their own sensitivity and cost accounting.
