# Can an observer forget while its history still moves another body?

**Relative Infinity™ · 25 December 2026 · Universal physics simulator**

[Original predictions](isolation-protocol.md) · [Stronger prediction](isolation-margin-protocol.md) · [Evidence and reproduction](isolation-runs.md) · [Assumptions and resources](isolation-inventory.json) · [Previous return](phase.md)

**Yes, in a closed classical model with specified contacts.** After zero or nine writes the same body exports its state, returns to precisely the same blank state and accepts three identical new writes. Its old carrier can never come back on these trajectories. Elsewhere a target starts moving in just one of the two histories. All 27 bodies are present from the start. No count, reset command, inspection result or externally timed change of law drives the apparatus.

| Old nominal writes | Original body after reset | After three fresh writes | Displacement of second body | Slow collector action | Final target speed |
|---:|---|---|---:|---:|---:|
| 0 | $(1,0)$ | $(1/2,\sqrt{3}/2)$ | +0.41408477 | 0.05944217 | 1/3 |
| 9 | $(1,0)$ | $(1/2,\sqrt{3}/2)$ | −0.13917266 | 0 | 0 |
| 18 | $(1,0)$ | $(1/2,\sqrt{3}/2)$ | +0.41408477 | 0.05944217 | 1/3 |

Mode pairs use the common rotating frame. The first body also has the same position, momentum and unused modes. The table gives the reduced calculation and ideal outgoing speeds. The [full integrations](observer-isolation.json) follow the same particles through every stage. Eighteen tests recurrence. Only labels 0 through 17 constitute the calibrated alphabet.

A second finding concerns **which question the apparatus can answer**. At the larger phase error tested, even a bounded-error position measurement cannot guarantee recovery of the whole label. The slow target still answers “was the label zero?” for every allowed preparation in that alphabet. It needs no numerical reconstruction of the displacement.

## What becomes independent of the past?

Keep the four operations [reset, export, isolation and erasure](../../../../../simulator/observation.md#what-does-it-mean-for-an-observer-to-forget) distinct. The first three hold here for the original body. The target supplies a counterexample to erasure of the zero versus nine distinction throughout this world. The departing writers and oscillator modes can also carry information. Nobody has to delete them to obtain local independence.

This is related to the causal break in [Pollock et al., *Operational Markov condition for quantum processes*, p. 2](https://arxiv.org/pdf/1801.09811#page=2). After re-preparing a subsystem one asks whether earlier interventions can still change its future through its environment. In our [previous experiment](phase.md) a returning blank supplied exactly such an input. Here we can follow that carrier and prove separation. This is a classical comparison for specified preparations, future inputs and contact graph. A Markov property for all interventions and times would be a much stronger assertion.

## One history with permanent couplings

The [equations of the register](register-protocol.md) supply free kinetic energy, unit-frequency mode actions and compact interactions. Write $w(r)=\cos^2(\pi r/2)$ for $|r|<1$ and zero outside. Its integral is one. An exchange between mode pairs $z_i,z_j$ contributes $\pi w(x_i-x_j)\operatorname{Im}(z_j^\dagger z_i)$ with the indicated order of the two ports. Hamilton's equations rotate the modes and apply opposite impulses. The [world](isolated_world.py) assigns each edge a pair on a physical body. The reference has two pairs that share its one position and momentum. These lanes and the prepared geometry are resources.

### Write and export

The mass-ten body starts at the origin at rest with modes $e_1$. All other masses are one. Eighteen incident writers have unit speed, seeded order and jittered arrivals. Active and balanced bypass states cost the same energy nominally. A full traversal rotates the storage pair by $\pi/9$ times the writer population difference. Real storage modes have zero imaginary coherence throughout these writes, so the body receives zero mechanical impulse. With active actions $g_i$ the result is

$$
a=(\cos\theta,\sin\theta),\qquad \theta=\frac{\pi}{9}\sum_i g_i .
$$

This records integrated action. An independent guarantee about arbitrary event counts would need a different argument.

The blank approaches at speed +1 in state $-e_1$, centred on the first body at time 96. This real contact rotates through $\pi/2$ with no force, sending $(a,-e_1)$ to $(e_1,a)$. The link stays in the Hamiltonian. Three further full writers arrive around 118, 122 and 126. They always encounter the same body state. Omitting the reset contact retains opposite signs for zero and nine even after the new task.

### Why the blank cannot return

The stationary reference at $X=12$ carries the primary pair

$$
b=e^{i\eta}\frac{-\sqrt{255}+i}{16}(\cos\alpha,\sin\alpha),\qquad \alpha=4^\circ .
$$

Its auxiliary pair is empty. The phase error $\eta$ rotates the complex amplitude, leaving the real-plane orientation fixed. During the isolated blank–reference encounter the exchange generator is constant. Put $r=x_B-x_R$, $G=\pi\operatorname{Im}(a^\dagger b)$ and

$$
m=4G=\frac{\pi}{4}\cos(\theta-\alpha)(\cos\eta-\sqrt{255}\sin\eta).
$$

The centre of mass moves at $1/2$. Relative energy conservation gives $\dot r^2=1-mw(r)$. Throughout the stated phase range $|m|<0.8$. The incoming positive root stays positive. The blank speed $(1+\dot r)/2$ is strictly positive even during the encounter. It enters at time 107 and takes at most $2/\sqrt{0.2}$ to cross. At separation the two speeds are exactly +1 and 0 again. The blank has no remaining obstacle ahead and the first body stays at rest. The other writers depart permanently. These facts extend isolation beyond the last numerical sample. A newly supplied reflector, force or return path could change that conclusion.

The stationary reference moves by half the excess transit time. Its displacement is

$$
D=\frac12\int_{-1}^1\left[(1-mw(r))^{-1/2}-1\right]\,dr
=\frac{2K(m)}{\pi}-1 ,
$$

where $K$ uses parameter $m$. No inspection instant is needed after separation. Position still requires a spatial reference. Exact rest matters, since an uncontrolled residual speed would accumulate a drift. The later real auxiliary contacts also exert zero force on this body under the specified preparation.

## How precisely must we prepare the reference?

The integral increases strictly with $m$. Each active action in $[0.99,1.01]$ gives a total angle in $[0.99n,1.01n]\pi/9$, and every intermediate total is attainable. We enclose the cosine over this arc and the independent phase factor over its allowed interval. For both signs of $m$ the [integer calculation](isolation_bounds.py) uses

$$
D=\sum_{j=1}^\infty \left[\binom{2j}{j}/4^j\right]^2m^j .
$$

It rounds outwards on a $10^{-18}$ grid with rational trigonometric bounds. The neglected absolute tail after 220 terms is at most $5(4/5)^{221}$. We compare adjacent ordered intervals, including both endpoints. An [arithmetic-geometric mean check](isolation_audit.py) separately evaluates the extrema.

| Unknown phase half-width | Smallest gap | Guaranteed full label at ±0.0005 position error |
|---:|---:|---|
| 0° | 0.002516879 | Yes |
| 0.020° | 0.001395488 | Yes |
| 0.025° | 0.001115132 | Yes |
| 0.028° | 0.000946916 | No |
| 0.030° | 0.000834771 | No |

Nine and ten limit every row. The gap crosses 0.001 between **0.0270532885° and 0.0270532889°**. A tie already fails. At a shared −1% gain and opposite hidden phases of +0.028° for nine and −0.028° for ten, the displacements are approximately −0.13810844 and −0.13716152. Their midpoint is an allowed reading for either. This obstruction applies to a single position reading with unknown phase on that trial. Extra calibration or observing other modes changes the experiment.

## Reading position by physical contact

An empty collector approaches from the left at $+v$. A source with two action units in its second component approaches from the right at $-v$. Their unperturbed paths cross at $X+1+s$ at time 152. These relations specify initial positions. Both couple to the empty auxiliary pair on the stationary reference. They have no contact with its primary modes. Their modes remain real during exchange, so their impulses vanish even when both potentials act together.

The effective displacement is $d=D-s$. At $d\le0$ the collector finishes before the source can supply anything. For $0<d<1/2$ use distance $u$ since the source first touched the reference. Over the overlap $0\le u\le L=2d$ put

$$
p(u)=\kappa\sin^2(\pi u/2),\quad q(u)=p(L-u),\quad
\kappa=\frac{\pi}{2v},\quad P(x)=\int_0^x p(u)\,du .
$$

Normalize source, auxiliary and collector amplitudes by the incoming $\sqrt2$. Starting at $(S,H,C)=(1,0,0)$, their derivatives with respect to distance are

$$
(S',H',C')=(-pH,\ pS-qC,\ qH).
$$

The last two form a driven rotation. A contribution $p(u)S(u)\,du$ to $H$ rotates through the remaining angle $P(L-u)$ before the collector leaves. Thus

$$
C(L)=\int_0^L p(u)S(u)\sin P(L-u)\,du,\qquad N_C=2C(L)^2.
$$

Near the edge $p(u)\sim a u^2$ with $a=\kappa\pi^2/4$. The leading amplitude is $a^2\int_0^L u^2(L-u)^3\,du/3=a^2 L^6/180$. This gives the proposed one-sided law

$$
N_C\sim 2\left(\frac{\pi^6}{180v^2}\right)^2d^{12}\qquad(d\downarrow0).
$$

At both speeds the last dyadic slope was **11.99998836** and the ratio to this formula at $d=2^{-10}$ was 0.99999731. At $v=1/3$ the model action there is only $3.48\times10^{-33}$. A scaled numerical check of the exponent says nothing about resolving so small a signal in a laboratory. The exponent depends on two transfers and the quadratic contact edges.

### When does the target move?

A unit mass at $X+10$ sees the collector's barrier of height $2N_C/3$. Its encounter begins after auxiliary exchange. The relative kinetic energy is $v^2/4$. If $N_C>3v^2/8$, the relative motion reverses and the equal masses exchange lab velocities. Below the threshold the collector passes and the target finishes at rest. Equality would require a separate limiting analysis.

| Speed | Zero-write action | Nine-write action | Required action | Moving nominal targets |
|---:|---:|---:|---:|---|
| 1 | 0.0008714022 | 0 | 0.375 | None |
| 1/3 | 0.0594421740 | 0 | 1/24 | 0 and the recurrence 18 |

Slowing the probes increases transfer time and lowers the barrier requirement simultaneously. At the slow speed, moving both launch paths by +0.5 shuts off the zero-write decision. Moving them by −0.6 after nine writes supplies about 0.16613 action and starts the target. Neither change alters the stored displacement. A delay of 32 units, a rigid translation of 47 and a second writer jitter seed preserve the intended comparison. Removing the blank–reference contact, either auxiliary contact or the source excitation prevents useful transfer. Removing just the target link leaves the collector excited and the target still.

### A stronger guarantee for a smaller question

After the first histories we [registered a second test](isolation-margin-protocol.md). Allow simultaneously ±1% on each old active write, ±0.030° unknown complex phase and $|s|\le0.001$ additional physical misplacement. Speeds, common timing, frequency matching, orientation and contact profile remain calibrated. The position meter and its reading error play no role in the physical decision.

| Probe | Certified bound on $N_C$ | Implication |
|---|---:|---|
| Slow, label 0 | ≥ 0.04489487 | Above 1/24 |
| Slow, labels 1–17 | ≤ 0.03810192 | Below 1/24 |
| Fast, labels 0–17 | ≤ 0.00162633 | Below 3/8 |

The [certificate](observer-isolation-margin.json) covers the continuum. The driven rotation gives $\sqrt{H^2+C^2}\le P(u)$, since $|S|\le1$ by norm conservation. Integrating $S'=-pH$ yields $1-P(u)^2/2\le S(u)\le1$. Partition the overlap by fractions of its length. For $L\le1$ the area of $p$ in each fractional cell increases with $L$, because both the length and the integrand increase at every fixed fraction. This bounds each positive integration weight using the two extreme lengths.

The [integer implementation](isolation_margin.py) encloses $P(u)=(\pi u-\sin\pi u)/(4v)$ by alternating series through powers 23 and 25. For the remaining angle $Q=P(L-u)$, the covered range is $[0,2.4]$. Bound $\sin Q$ below by the maximum of zero and the smaller endpoint value of $Q-Q^3/6$, and above by $\min(1,Q_{\max})$. Account for a possibly negative lower bound on $S$ before summation. Square a positive lower bound and an absolute upper bound and multiply by two. All 36 decisions separate with at most 256 cells and two displacement subintervals. Three earlier enclosures straddled the threshold and remain in the file. The result does not assume that collector action is monotone in displacement.

## What paid for the decision?

The [repeated interrogation study](lifetime.md) follows the retained excitation, physical clearing, environmental drift and a supply relay. Its [finite description](finite-reader.md) gives the minimum number of predictive states for a specific binary question.

Nominal initial action is 26. The writers supply 21, the original body, blank and reference one each, and the source two. The initial kinetic energy is $11+v^2$ and momentum is 22. Total energy is $37+v^2$. Charge each actual writing action and remove two units in the empty-source control. The numerical energy monitor includes contact potentials during transit.

In the slow zero-write split history the source, auxiliary and collector finish with actions about 0.002471, 1.938085 and 0.059444. After nine writes the auxiliary holds essentially all two units. In the first history the moving target inherits kinetic energy $1/18$ from the incoming collector. The stored position controls access to that resource. The reader consumes a prepared source, launch geometry and fresh bodies. This run establishes a single use. Reuse, replenishment and tolerance to imperfect auxiliary phases are open.

Martin Hajduch proposed the stationary reference and autonomous reader. OpenAI Codex contributed derivations, implementations, the stronger uncertainty test, checks and writing. The two solvers provide internal numerical agreement. No external replication, experimental confirmation or Level 5 simplification is claimed. The [inventory](isolation-inventory.json) keeps the preparations and material connections visible even though all interaction terms were available before this experiment.
