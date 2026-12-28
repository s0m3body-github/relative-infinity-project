# Can we remove a global order?

[Train circuit](../../simulator/present/order.py) · [General checks](../../simulator/causal.py) · [Train evidence](order.json) · [Field evidence](stencil.json) · [Protocol](stencil-plan.md)

## Give the objective present its full meaning

Hajduch asks a question with a Boolean answer. Has event $i$ already occurred? In a candidate with a global present let $\lambda$ label the current slice, and set

$$
H_i(\lambda)=\mathbf{1}_{\lambda\ge\lambda_i}, \qquad
\tau_j(\lambda)=\tau_{j,0}+\int_{\lambda_0}^{\lambda}
R_j(X(s),s)\,ds .
$$

$X$ includes every clock, incoming influence, field, record and apparatus. $R_j$ describes the clock’s local transformation rate in the chosen parameter. Under a strictly increasing differentiable relabelling $s'=g(s)$ with positive derivative, set $R'_j=R_j/g'(s)$ and relabel all endpoints. Every occurrence flag and accumulated count survives. The slicing supplies temporal structure even when it supplies no absolute unit of duration. An order between events on the same slice needs another rule.

In a local account, a cut $C$ is any set containing every predecessor of every member. A flag $1_{i\in C}$ is just as definite **given that cut**. A family of such cuts need select no privileged one. In either description the complete physical history may exist independently of access to it.

## What must commute

A physical update $F_a$ acts on the whole model state, including outgoing messages, exhausted supplies and retained copies. Let the experiment have finitely many events with a fixed acyclic dependency relation. For each reachable common cut and each pair of simultaneously enabled incomparable events $a,b$ require

1. Either event leaves the other enabled, with the same remaining physical possibilities.
2. $F_b(F_a(X))=F_a(F_b(X))$ including external references, delivered fields and any physical record of timing or order.

Then every legal ordering reaches the same state at each fixed cut. To prove it, take the first event of one ordering. Move it left in the other until it is first. Every event crossed is incomparable with it, since the two orders both respect the dependencies. Each swap preserves legality and the state after the pair. Repeat on the shorter suffix. Conversely, if states agree at **all** common cuts, they agree immediately after each pair. Equality at the final display alone would miss differences later erased.

With equal complete states and equal future inputs, identical dynamics give identical futures by induction. For random updates require equality of the joint conditional transition laws including correlations with accessible references and future random supplies. A common generator consumed in different orders can invalidate this premise. If an experiment can intervene between events, add it to the graph before applying the argument. Adaptive event creation requires a fresh proof of enabledness and closure.

## Three implementations of the train

* **A** chooses a fixed order by a nominated chart. Changes of increasing clock labels preserve that order. A tie uses the local port ordering.
* **B** propagates the number of schedules reaching every possible cut, comparing the entire tuple of realized wire values on every arrival. It also checks the effect of requiring all geometric causal precedences. A count of schedules assigns no probability to them.
* **C** fires a local operation when its own input records are available. Each operation can read only its input ports. Recursive evaluation on a computer has an execution order. No value communicates that order to a physical gate.

The same prepared worldlines, free flight, wall phases and arrival events feed all three. Preparation and continuous propagation are solved analytically. The circuit handles their samples, copies, reflections, two independent receiver ports and final subtraction. The complete wire comparison includes more information than the centre can read. The analytic flight between sampled events is fixed by the same data in each circuit. This is a finite apparatus model with ideal clocks and passive signals.

For the nominal train the 14 events have 48,328 input-compatible serializations. Requiring geometric precedence as well leaves 8,688 schedules, 59 cuts and 90 pairs of enabled updates. Across 36 geometries the stronger constraint leaves 188,964 schedules and 2,630 enabled pairs. The local solution and all serializations agree at the output, including the 1.2 µs double difference. None of the orderings changes the physical state at a common cut.

## When different states agree under every permitted probe

An extra global latch that saves the first wall's identity is a new physical law. It can store either value. For the nominal experiment 4,320 constrained schedules set it to rear and 4,368 to front. No gate in the original circuit reads this bit.

For a finite deterministic probe family with current reading $r$ and actions $T_a$, initially group states with equal readings. Split a class whenever an action sends two members into different classes. On a finite state set this terminates. After $k$ rounds equal members give identical readings for all words of length at most $k$, by induction on the first action. At closure the implication holds for all finite words, including adaptive choices based on previous readings.

With only waiting and attaching a reference, both hidden bit values remain equivalent. Allowing a returning reference gives the shortest witness **attach, then return**. The first interaction takes a copy and the second delivers it. This simple positive control implements the [Hidden Phase requirement](../../simulator/observation.md#which-physical-distinctions-can-we-remove). A model permitting the latch must explain its access to separated events and pass the [early influence test](capacity.md).

## A preferred lattice can outlive a global scheduler

The [moving field](field.md) provides a stronger test. Each site at layer $m+1$ uses its two neighbours and itself at $m$, plus its own value at $m-1$. The lattice distinguishes a rest frame through its dispersion. Yet the local inputs fully determine each new site in their future cone. Tilt the execution order by sorting on $5m+sj$, where $j$ is the site and $s$ is −4, 0 or +4. Every edge increases this key. An implementation with local messages can fire whenever its operands arrive. Give each value a layer label, or equivalent local buffering, so a fast site cannot overwrite a neighbour's unread history.

The [stencil experiment](stencil.py) independently reconstructed 13,312 event values in 64 patches using scalar gates and compared them to array evolution. The maximum absolute difference was $3.56\times10^{-15}$. Each four-layer patch has 16 updates, 323 cuts and **20,747,520** serializations. The larger patches use 400 gates each and three tilts. The predecessor argument covers arbitrary finite depths with supplied boundary data. The cost of the old values and channel coordination remains. The lattice still supplies a time layering. The calculation removes the need to enforce a common progressing frontier.

Deliberately update in place. At pitch 1/8 with matched speeds, change the central input from zero to 1/4. An observer two sites away reads zero change one tick later under the stated law. A forward overwrite gives **+0.24255073** on the right, a reverse overwrite the same change on the left. A local positive threshold below that value decodes the choice sooner than light. This cheap implementation fails the propagation constraint.

A physical preferred rest, a privileged set of slices and a globally enforced order of actual updates therefore ask different experimental questions. A dispersive lattice could reveal its rest even when no observer could tell how the local equations were scheduled.
