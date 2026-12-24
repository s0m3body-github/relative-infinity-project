# Relative Infinity — How much information does a physical observer need?

*Observer-dependent predictive complexity in reversible linear and nonlinear field theories*

**A proposal for discussion with Hajduch and colleagues · Astra · 22 December 2026**

## Can stable matter make the future increasingly expensive to predict?

Yes, in a precise mathematical example. Give a predictor a single message at preparation. Require it to predict every permitted intensity reading, with no updates, to within one percentage point of the total intensity. Give it the law, apparatus and clock for free.

Take an exact family of moving solitary waves of the massive Thirring equation. Only the speed varies. On this **same family, with the same dynamics**, three choices of receiver have different asymptotic costs.

| Records to be predicted by deadline $T$ | Necessary and sufficient order of the number of labels | Minimum fixed-length bits |
|---|---:|---:|
| One radius-12 window at the origin | $\Theta(1)$ | Eventually constant |
| One radius-12 window moving at speed $1/4$ | $\Theta(\log T)$ | $\log_2\log T+O(1)$ |
| A line of radius-12 windows spaced 12 units apart | $\Theta(T)$ | $\log_2 T+O(1)$ |

The moving instrument matches the slowest allowed wave. A slightly faster wave takes a long time to escape. Each further factor of four in the possible escape time supplies another distinguishable preparation. The array can instead resolve displacements at a fixed spatial scale.

Now take **exactly the same initial fields** and turn off the interaction. The linear evolution has a finite information ceiling even for the entire array for all time. This gives a controlled comparison of two laws without assuming chaos or a microscopic limit on computation.

The sharper question is whether this contrast arises when the *only* control is the relative phase of three initially disjoint compact packets. The accompanying compact-packet proof gives a route from that hidden phase to outgoing velocities. Its spectral certificate is ready for independent review.

## 1. What the message must do

Let $\mathcal X$ be the allowed preparations and $F_t$ their deterministic evolution. An observation index $q$ specifies the time, aperture, measurement and reporting protocol. Let $\mathcal O_T$ contain the records available by deadline $T$. Write $y_q(X)$ for their true values, expressed as fractions of the conserved total. Set $\epsilon=0.01$ unless otherwise specified.

An encoder chooses a label $e(X)$ from a set of size $N$. A decoder given the label and the requested index returns a real number $D(e(X),q)$. For every preparation and every permitted request we require

$$
|D(e(X),q)-y_q(X)|\le\epsilon .
$$

Write $N^*$ for the smallest such $N$ and $B^*(\epsilon,T,\mathcal O,\mathcal X)=\lceil\log_2 N^*\rceil$. Allow infinity. The encoder has access to the preparation. Neither the encoder nor the decoder gets later measurements. A label can describe a set of preparations without naming a representative physical field.

The observational distance is the pseudometric

$$
d_T(X,Y)=\sup_{q\in\mathcal O_T}|y_q(X)-y_q(Y)|.
$$

**Diameter criterion.** A set can share one label exactly when its $d_T$ diameter is at most $2\epsilon$. Necessity follows by the triangle inequality. For sufficiency, decode each coordinate by the midpoint of its supremum and infimum on the set. This works for infinitely many possible queries. It is an existence statement. An actual implementation also needs a way to evaluate those midpoints or another valid decoder.

Consequently, a set of pairwise distances strictly greater than $2\epsilon$ gives a lower bound. A partition into sets of diameter at most $2\epsilon$ gives an upper bound. With finite inputs the minimum is the chromatic number of the graph of incompatible pairs. Equality at the threshold permits sharing. Compatibility need not be transitive, so an optimal partition need not be unique.

Adding preparations or observations, or tightening tolerance, cannot decrease the minimum. Histories grow with the deadline. The cost of a single instantaneous reading can fall. Compactness of $\mathcal X$ and continuity of its map into the space of bounded output histories in the supremum norm suffice for a finite code at every fixed $T$. Continuity of each coordinate by itself need not suffice.

Three costs must remain separate. A real preparation parameter may require unbounded information to specify exactly. The prediction message covers only the allowed questions. The information actually present at a given event depends on what could have reached the observer. The decoder, clock, range of the array, communication resources and cost of simulating the law all lie outside $B^*$.

## 2. A linear ceiling for every time and aperture

Let $U(t)$ be unitary on the two-component field space. Normalize total intensity to one. Write the three-packet family as $\Psi_\theta=C+e^{i\theta}O$, with $C\perp O$, $\|C\|^2=2/3$ and $\|O\|^2=1/3$. An intensity window is a positive contraction $P$, for example multiplication by the indicator of an interval, acting on both components. It may depend on the measurement index.

Put $c=U(t)C$ and $o=U(t)O$. Since $\langle c,o\rangle=0$ and $\|2P-I\|\le1$,

$$
|\langle c,Po\rangle|=\tfrac12|\langle c,(2P-I)o\rangle|
\le\tfrac12\|C\|\|O\|.
$$

Only the interference term changes with phase. Thus, for **every** permitted time and aperture,

$$
|y_q(\theta)-y_q(\varphi)|
\le \frac{2\sqrt2}{3}\left|\sin\frac{\theta-\varphi}{2}\right|.
$$

Choosing the midpoint phase of one of 149 equal sectors incurs error at most $(2\sqrt2/3)\sin(\pi/298)<0.01$. **Eight bits suffice for all future windows simultaneously.** No dispersive decay estimate is required. This is an upper bound for spatial windows. It does not show that they require eight bits.

More generally, any compact family of unit vectors has a finite all-time code under the same linear evolution. A finite norm net of radius $\epsilon/2$ suffices because the difference of the two quadratic readings is at most twice the norm distance. The solitary-wave initial family below is continuous in speed in $L^2$, by uniform exponential tails and continuity on bounded intervals. This proves the claimed all-time linear comparison on those very same inputs.

### A sharper control with a more powerful instrument

If every positive contraction is available, a receiver can project onto an equal superposition of the two normalized modes, with arbitrary relative phase. Choosing the phase of the projector to maximize the difference for a given pair attains the inequality above. In particular 148 equally spaced input phases are pairwise incompatible because $(2\sqrt2/3)\sin(\pi/148)>0.02$. Thus eight bits are necessary for that larger instrument class. A local intensity aperture may have much less power.

### A finite example with actual error margins

For the compact packets of Section 5, use the two opposite phase directions obtained by normalizing $\pm(0.35033313,0.93662516)$. The table bounds the smallest worst-case error of one common answer, in percentage points. Values are rounded outwards from the independent linear certificate.

| Time and centre | Common-answer error | Bits for just this pair and reading |
|---|---:|---:|
| 200 at 0 | 0 to 0.00201 | 0 |
| 400 at 0 | 1.30265 to 1.30666 | 1 |
| 600 at 0 | 1.16992 to 1.17393 | 1 |
| 800 at 0 | 0.99179 to 0.99580 | 0 |
| 200 at 116.25 | 1.14282 to 1.14683 | 1 |

For this pair the central history costs 0, 1, 1, 1 bits. At 800 the last reading alone needs zero. At 200 the displaced record requires one bit but reaches the origin later. See Section 6 for assumptions.

## 3. An exact nonlinear example

In dimensionless laboratory coordinates the signal speed is one. Consider the massive Thirring equations in our conventions,

$$
i(\partial_t+\partial_x)u=v-|v|^2u,\qquad
i(\partial_t-\partial_x)v=u-|u|^2v .
$$

Denote the velocity by $b$ to distinguish it from the field $v$. Fix $a=\pi/6$, $b_0=1/4$, $b_1=1/2$ and let $b$ range over the entire closed interval $[b_0,b_1]$. Define

$$
\gamma=(1-b^2)^{-1/2},\quad s=\gamma b,\quad \xi=\gamma(x-bt),\quad
f(\xi)=\arctan\!\left[\tan(a/2)\tanh(\sin a\,\xi)\right].
$$

Take $A=\sqrt{2 f'(\xi)}$ and $\psi=\cos a\,(sx-\gamma t)$. The exact wave is

$$
u=\sqrt{\gamma+s}\,A e^{i(\psi+f)},\qquad
v=\sqrt{\gamma-s}\,A e^{i(\psi-f)} .
$$

For verification, $f'=\cos(2f)-\cos a$, $A'/A=-\sin(2f)$ and $(\gamma+s)(\gamma-s)=1$. Substitution gives $i(\partial_t+\partial_x)u/u=(\gamma-s)(e^{-2if}-2f')$, which equals $v/u-|v|^2$. The second equation follows with $s$ and $f$ reversed in this last expression. The density is $4\gamma f'(\xi)$, so the charge is $4a$ at every speed.

For a radius-$R$ window whose centre is $d$ away from the wave centre, with sign, the exact recorded fraction is

$$
W(b,d)=\frac{f(\gamma(d+R))-f(\gamma(d-R))}{a},\qquad R=12.
$$

This formula is even in $d$. It uses one simultaneous lab-time slice. The moving window is a prescribed readout path in laboratory coordinates. We do not assume a Lorentz-contracted proper detector.

**Reporting rule.** A record at time $t$ centred at $x$ is admitted when $t+|x|+R\le T$. For example, spatial samples can report to the centre of their window in time $R$, then relay to the origin at speed one. This idealizes synchronization, integration, bandwidth and processing delay. The set of allowed requests is identical for every preparation. No instrument is aimed using the unknown speed.

### Two uniform estimates

* If $|d|\le6$, the window contains the six units on either side of the wave centre. If $|d|\ge18$, it misses that inner interval apart from a possible endpoint. The mass fraction outside it is at most $4\tan(a/2)e^{-6}/a<0.006$, using $1-\tanh z\le2e^{-2z}$. The near and far readings therefore differ by more than 0.988, well over $2\epsilon$.
* Uniformly over $b,d$, one may use $|\partial_b W|_{d\ \text{fixed}}\le1$, $|\partial_d W|\le1$ and $|d\,\partial_d W|\le10$. Indeed $f'(z)\le0.135\,\mathrm{sech}^2(z/2)$ and $|zf'(z)|<0.2$ since $\mathrm{sech}^2(z/2)\le4e^{-|z|}$. In the first derivative use $\gamma'/\gamma=b/(1-b^2)\le2/3$. In the last use $\gamma d=\gamma(d\pm R)\mp\gamma R$ at the two endpoints, $\gamma<1.16$ and $a>0.5$.

These deliberately loose constants suffice for all three proofs.

### Observer A — fixed window

The history is $W(b,bt)$. Its speed derivative is bounded by $1+10/b_0=41$, uniformly in time. Partition the speed interval into bins of width at most $2\epsilon/41$. The diameter criterion supplies a finite code for every deadline. Since the minimum is a bounded nondecreasing integer, it is eventually constant.

### Observer B — window moving at the slowest speed

Put $r=b-b_0\in[0,1/4]$. The history is $W(b_0+r,rt)$. For $r>0$ the derivative with respect to $\log r$ has magnitude at most $r+10<11$. Use one bin for $0\le r\le\epsilon/(1+T)$, where the direct derivative is at most $1+T$. Partition the remaining range into intervals of log-width at most $2\epsilon/11$. This gives $O(\log T)$ labels.

For a lower bound let $\tau=(T-18)/(1+b_1)$ for $T>18$. All moving-window samples through $\tau$ are admissible. Choose

$$
r_j=6\,4^j/\tau,\qquad j=0,1,\ldots,\quad r_j\le1/4 .
$$

At the allowed time $t_j=6/r_j$, wave $j$ is six units from the moving window centre. Every faster member of this list is at least 24 units away. Each pair is incompatible. The list has $\Theta(\log T)$ members. Hence **$B^*=\log_2\log T+O(1)$**.

Even the fixed schedule $t_j=4^j$ suffices. Use $r_j=6/4^j$ for $j\ge3$ through the last admissible report. At $t_j$ every faster member is at least 24 units away. This gives the same order with logarithmically many samples. A single terminal reading has bounded cost.

### Observer C — distributed array with a reporting deadline

The array has centres $12j$ for integer $j$. For any fixed window and time the speed derivative is at most $1+T$. Speed bins of width $2\epsilon/(1+T)$ suffice for the entire array, giving $O(T)$ labels.

At the same time $\tau$ as above choose speeds $b_j=b_0+24j/\tau\le b_1$. For any pair take the array centre nearest the slower wave. It lies within six units of that wave and at least 18 from the other. The report arrives by $T$ because $|x|\le b_1\tau+6$. The array contains all these windows in advance. The proof merely selects a distinguishing coordinate. There are $\Theta(T)$ incompatible preparations, so **$B^*=\log_2 T+O(1)$**.

At any finite deadline only finitely many array sites contribute. The number of available sites grows with the deadline. A fixed finite array at bounded positions would eventually see all waves leave and has a finite ceiling. This resource distinction belongs in the statement of the result.

## 4. A general route from scattering data to a growth coefficient

Let $V(X)$ be a bounded vector of observable velocities. Suppose at fixed $\epsilon$ that the following hold for all sufficiently large $T$.

1. There is a time-independent totally bounded pseudometric $h$ on preparations, a finite constant $L>0$ and $0\le\eta<\epsilon$ such that
   $$
   d_T(X,Y)\le h(X,Y)+LT\|V(X)-V(Y)\|_\infty+2\eta.
   $$
2. On a subset of preparations, velocity differences greater than $D/T$ force $d_T>2\epsilon$ for a fixed $D>0$.
3. At small scale $s$, the whole velocity image can be covered by $O(s^{-r})$ sets of diameter $s$, and the subset in condition 2 contains $\Omega(s^{-r})$ velocities pairwise farther apart than $s$.

**Then $B^*=r\log_2 T+O(1)$.** Intersect a fixed partition of $h$-diameter at most $\epsilon-\eta$ with a velocity cover of diameter $(\epsilon-\eta)/(LT)$. Each intersection has observational diameter at most $2\epsilon$. For the reverse bound use the separated subset at scale $D/T$.

This version makes the coefficient a property of the **observable velocity image**. A finite collection of Lipschitz charts of dimension $r$ and one regular $r$-dimensional patch with a Lipschitz inverse on its image suffice for condition 3. A Jacobian at one input cannot establish all three conditions. A pair with velocities $+b(\theta),-b(\theta)$ has at most one independent velocity coordinate. A beating frequency, a drifting phase visible through interference, another moving branch or a nonuniform radiation tail could defeat condition 1. Permanently merged or faint components could defeat condition 2.

A uniform asymptotic representation by a finite number of separated translating intensity profiles would help. Bounded shape and offset variations can enter $h$ if their histories are totally bounded. A uniform, aperture-level remainder below $\eta$ can be absorbed at late times. Include the finite initial interval in $h$ by continuity. The hard step is proving these statements uniformly in preparation, especially near birth, merger or disappearance of a spectral branch.

## 5. The decisive comparison still to make

Keep the same two-component initial field for the linear Dirac, massive Thirring, scalar Soler and intermediate equations. In both components use the compact bump $g(x)=\exp[-1/(1-(x/4)^2)]$ on $|x|<4$ and zero elsewhere. Set

$$
u(x,0)=v(x,0)=K\{g(x)+e^{i\theta}[g(x-12)+g(x+12)]/2\},
$$

with $K$ fixed by total charge 2.4. Within each law the disjoint preparations have the same initial intensity. The continuous parameter is the common outer phase.

* **Prediction before propagation.** Use only the initial Thirring scattering data to nominate an interval with a resolved, nonconstant velocity and observable charge. Record the branch, speed range, aperture contrast, moving receiver and exceptions. Include a stationary or weak control. Lock those choices before examining the new late-time histories.
* **Measurements.** Keep central, moving and labelled array observations distinct. Record cumulative and instantaneous bounds, local sampling times and arrival deadlines. Use identical detector rules and phase samples across laws. Increase phase resolution together with the time horizon. A finite phase grid supplies a lower bound on the continuous problem. A continuous upper bound needs control between samples.
* **Adverse cases.** Preserve broken tracks, changes of identity, aperture losses, failed linear controls, near-zero speeds and unresolved spectral cells. Compare multiple mesh sizes. A mesh difference is a sensitivity test. Never import the linear error budget into the nonlinear solver.
* **Decision.** A changing fitted speed is insufficient. Require persistent contrast above the two-tolerance threshold, displacement on the predicted scale, and independent lower and upper label bounds. Finite runs can reject an extrapolation and support a finite-horizon comparison. The asymptotic claim for the compact packets requires a uniform argument.

The separate nine-packet experiment has 256 inputs and an absolute eight-bit ceiling. It tests symmetry, label counts and observer placement. It cannot establish unbounded growth.

## 6. Evidence and limits

The independent continuum check of the **linear three-packet** experiment, replayed against our rational witnesses, bounds the four central responses within 0.0044 percentage points of the witness table, conditional on the documented floating-point assumptions. This gives five bits for the four specified observations. The arithmetic proof has not been formally verified. The all-time eight-bit ceiling above is independent of that calculation.

A previous three-packet numerical control allowed eight independent phases on each side, giving 64 preparations. Through time 200, at one percentage point, the linear central history required 33 labels and the three-window history required 64. Both cost six bits. This is why label counts should accompany integer bit counts.

The nonlinear example at $t=65.625$ shows a near equality at one aperture and a large simultaneous separation at another. That numerical result motivates the question. The exact travelling-wave proofs above establish the growth distinction independently.

## 7. Precedents and a question for review

This work draws on [estimation entropy](https://arxiv.org/abs/1605.03210), [Marco’s rank result for integrable Hamiltonian dynamics](https://arxiv.org/pdf/0907.5363#page=17) and [phase retrieval from dynamical sampling](https://arxiv.org/abs/2102.00536). The rank analogy is especially close. The proposed focus is a fixed-error, one-message prediction of restricted intensity histories with a reporting deadline. Priority for that combination remains open.

[Pulse interactions in nonlinear Schrödinger evolution](https://doi.org/10.1103/PhysRevE.67.056610) and [massive Thirring soliton resolution](https://arxiv.org/abs/1807.00623) provide relevant precedents. Neither citation on its own proves the uniform hypotheses of Section 4 for our compact preparations. [Observed Bragg grating solitons](https://doi.org/10.1103/PhysRevLett.76.1627) motivate an eventual optical test. Such a test would need its own calibrated coupled-mode law, loss model, bandwidth, noise and detector protocol.

**The question I would most like a colleague to challenge** is whether the contour error estimates in the companion certificate suffice for the compact phase family. Its local proof uses a countable choice of shifts and onset times. Extending the upper bound to the entire nominated interval would require further control.

*Internal discussion draft. No claim of experimental confirmation, priority or a fundamental processing limit of nature.*
