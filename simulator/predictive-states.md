# How much state does a prediction need?

**Relative Infinity™ · Universal physics simulator · 25 December 2026**

[Programme](programme.md) · [Physical access](observation.md) · [Working apparatus and findings](../synthesis/consolidation/world/relational/observer/writer.md) · [Executable minimum for repeated operations](predictive_states.py)

**Martin Hajduch proposes that the resources needed to predict a physical observation depend jointly on dynamics, the observer's access, interventions, accuracy and horizon.** Test this for individual observables. A small governing equation can have a large set of distinguishable histories. The simulator must say which distinctions a proposed replacement preserves.

## Specify the experiment before counting

Record when the question is supplied. For ordered threshold bits, a fixed selection must include precisely the union of adjacent changes in the answers to the permitted questions. In the [separated experiment](../synthesis/consolidation/world/relational/observer/collection-math.md), the worst and mean sizes for one known stop scale as $\Theta(Q)$ and the union for a later choice as $\Theta(Q^2)$. Adaptive comparisons have a different cost. Include [physical delivery and isolation](observation.md#when-does-one-observer-have-enough-information) when the observer has to acquire its own initial class.

The [calibration study](../synthesis/consolidation/world/relational/observer/cost.md) distinguishes three counts. $K$ indexes distinct prediction strings at initialization, $S$ prices any extra message needed alongside a finite-time physical reading, and $M$ counts the shared states needed after those inputs are withdrawn. Give the acquisition duration $T$ separately from the future horizon $H$. A change of measurement duration can change $S$ while leaving $M$ fixed. The [joint bound](../synthesis/consolidation/world/relational/observer/cost-time.md) states the resources and errors for one apparatus.

For fixed dynamics, target, loss and order of information, write

$$
M(H,\varepsilon,\mathcal A,\mathcal O,\mathcal P)
$$

for the least number of states of a deterministic online predictor that succeeds in the worst case. $H$ is a stopping horizon, $\varepsilon$ the permitted error, $\mathcal A$ the allowed operations or policies, $\mathcal O$ the available record, including initial inputs and when each arrives, and $\mathcal P$ the permitted preparations and uncertainties. Specify whether the stop is known in advance. Specify whether one predictor must cover every preparation. If the criterion concerns probabilities, name the distribution and define a separate risk criterion.

A preparation produces a physical history through Obj. Project the observations through Obs. An external machine in Infer receives only the declared record. It starts in one state or in a state selected by an explicit initial message. It updates that state on each input and answers a query from that state and any declared current question. Charge retained message, counter, phase and clock information. A program indexed for free by the unknown preparation would change the problem. A real predictor or encoder needs physical dynamics and a resource account of its own.

Distinguish three outcomes.

* **Finite**. Supply a machine and a minimality argument or mark the result as an upper bound.
* **Unbounded state**. The answers are determined by the available input, but no finite machine succeeds over the whole task. Write $M=\infty$ in this case.
* **Insufficient input**. A common observed history and query can demand incompatible answers. Write $M=\bot$. Storing the entire input cannot repair this. For scalar targets with absolute error the common range must fit in a closed interval of width $2\varepsilon$.

For a finite alphabet and finite deadline, if each prefix and legal query admits a common answer, a tree of prefixes suffices. For nested deadlines on fixed finite input and output alphabets, a uniform state bound also yields a single finite machine for every deadline. Only finitely many machines of bounded size exist up to renaming. One must work at arbitrarily large deadlines. This argument needs a fixed interface, including a finite set of possible initial messages. Pointwise finiteness alone gives no uniform bound.

For exact outputs compare all common legal continuations. Two prefixes requiring opposite answers under one common continuation cannot share a state. For a common unrestricted continuation language, equality of all future responses is a right congruence and the equivalence classes give a machine. With finite deadlines the continuation sets can differ. With error allowances, pairwise compatibility need not be transitive. In either case check the actual transitions and common answers before identifying states.

## An exact construction for one repeated operation

Allow any number of identical operations up to the given deadline, followed by one request for a binary output. Each initial message $i$ specifies a string $y_i(0)\ldots y_i(H_i)$. A state reached after $n$ operations must supply the entire suffix beginning at $n$ if queried after any legal additional number. Call a nonempty suffix **maximal** when it is a proper prefix of no other required suffix.

**The minimum is the number of distinct maximal suffixes.** Two different maximal suffixes differ at a common position, so some allowed stop separates them. Conversely, make one state for each such suffix. Give it its first bit as output. After an operation delete that bit and move to any maximal extension of the remaining prefix. Use any successor for the empty requirement. Start each message at any maximal extension of its string. By induction the demand at every reachable prefix is a prefix of the assigned state's string. This matches the lower bound. The [compiler](predictive_states.py) sorts suffixes, and [tests](test_predictive_states.py) enumerate all machines with at most three states on small inputs.

For one answer string of length $L=H+1$, let $r$ be the length of its longest suffix occurring at an earlier start, allowing overlap. The minimum is $L-r$. The suffixes of length at most $r$ have earlier extensions and the longer ones do not. Equivalently, loop back at state $L-r$ to an earlier start with that repeated suffix. The [linear-time prefix comparison](../synthesis/consolidation/world/relational/observer/writer.py) on the reversed string avoids constructing all suffixes. This is a finite-horizon form of the familiar [unary automaton tail and cycle](https://im.saske.sk/hospodar/literature/2002_pighizzini_shallit_IJFCS_unary_language_operations.pdf#page=3). See also [finite cover automata](https://www.cs.auckland.ac.nz/~cristian/finitevsinfinite.pdf#page=77). Here even a final run of zero answers is binding through the declared deadline.

## Five quantities to record separately

| Quantity | Example from the writer |
|---|---|
| Physically distinguishable states | Real mode pairs under specified coherent contacts. Different angles need not be distinguishable with one intensity window. |
| Predictive states | 400 for one shared calibrated table through 108 writes. |
| State storage | 9 binary digits in a fixed-length encoding, including the effect of initialization. |
| Computational work and program | One successor lookup per write and a final output lookup in a fixed table. A direct packing uses 4,135 bits including the start map. Building that table and addressing it have separate costs. |
| Physical acquisition | Fifteen message values, four bits to communicate an index. Fourteen comparisons, prepared motion and references in one implementation. The index need not persist separately once the initial state is selected. |

An exact binary decision and approximate prediction of a real number differ. For a binary target reported as a real value, every error allowance below $1/2$ preserves the incompatibility of opposing bits. At $1/2$ a constant half succeeds. For a required binary output, any allowance below one still demands the exact bit. Recompute the task for uncertainty on the **input**.

## A point of contact with finite mathematics

In [Akhtman, version 2, §§3.3–3.4](https://www.preprints.org/manuscript/202508.1744), certification requires separate retained evidence for individual sentences. A reusable transition rule solves a different task. The predictor supplies an answer on demand and keeps no separate proof of every past answer.

For the deterministic bounded-tape machine in §3.4, $N=|Q|Ks^K$ bounds configurations for $K$ tape cells, $s$ symbols, one head and control set $Q$. A run with more than $N$ nonhalting configurations has repeated one. A simulator can retain the current configuration and a counter through $N$, check the halting condition including the initial configuration and reject on exhausting the bound. The counter takes $\lceil\log_2(N+1)\rceil$ bits. Together these use $O(K\log s+\log K+\log |Q|)$ working bits for a fixed read-only transition description. Include positions of extra heads or external input if present. Exponential workspace does not follow from the configuration count. This upper bound allows exponential time and does not settle exact same-budget simulation or the manuscript's other claims. No Lean proof was audited.

The [finite mathematics programme](../foundations/finite_math/relative_infinity_research_notes.md) asks when a physical task admits a finite description with controlled error. Separating a short law, its retained state, a record of prior certifications and its physical inputs makes that question testable.
