# Finite histories, clocks and operational distance

[Emergent Cosmology](README.md) · [Earlier information question](../../repo/publication/drafts/hidden-phase/paper.md)

## A finite-state obstruction

Suppose a closed classical world has at most M distinguishable complete states. Its state includes all clocks, all propagating messages, any memory used by observers and any variables controlling future transfers. A fixed deterministic rule sends each state to the next. An observer has a fixed emission and echo protocol. The clock makes at most B ticks per update. A return is locally recognizable from the state, including whatever is required to match the pulse.

**A successful first return after launch takes at most M updates.** Otherwise, before the first recognized return two states must agree. Their futures are identical, so an earlier return would already have occurred. Equivalently, if the system repeats with the request pending and no return, it will never return. A reversible update on the finite set is a permutation and every complete history is periodic from the start. In the irreversible case there may be a transient before an eventual cycle.

Consequently any successful distance measured by half the elapsed clock count is bounded by BM/2 in light ticks. An indefinitely increasing sequence of these readings is impossible in that one fixed world. An unanswered pulse is a different observation from an arbitrarily large successful reading. Tracking an unbounded winding number in an external device adds state. A family of larger worlds can postpone recurrence for every specified finite experiment.

This conclusion depends on a finite set of *complete* states. A finite number of sites with a continuum of allowed local values, a finite alphabet on infinitely many sites, and a finite number of operations per unit time are different conditions. For a finite quantum system an arbitrary pure state also need not range over a finite set. The permutation argument does not cover those cases.

## How much can a receiver learn?

For a fixed deterministic receiver and initial condition in a set of M possibilities, all finite and infinite transcripts together can distinguish at most M alternatives. Under a prior, information about that initial condition is at most log₂ M bits. A sharper answer counts the distinct complete receiver histories. If there are K, an exact one-message predictor needs ⌈log₂ K⌉ binary digits in a fixed-length code. Each different history requires a different message, and a label of the equivalence class suffices for an unbounded decoder with the rule.

For a fixed observation of the state at each tick, partition the M states by their first n readings. Each longer partition refines the last. Once two successive partitions agree, the next-state rule preserves those classes and further refinement is impossible. Starting from the empty record, at most M−1 strict refinements can occur. This gives a finite exact test in principle. A clocked observer who sometimes receives nothing must specify whether silence is recorded and how it is timed. Noise, externally selected questions and tolerances change the task. This finite exact result does not transfer the label counts in Hidden Phase, which use continuous preparations and specified readout tolerances.

A finite bound on *new information about the initial condition* permits infinitely many repeated events. It implies neither exhaustion of useful work nor a literal last event.

## Finite links with continuous state can behave differently

For a counterexample to a bound based on site count alone, let a ring have a fixed number of sites. Each has a real register x updated by x ↦ x+1, an invertible operation. Initially x = 0 everywhere. A probe advances 1/(1+|x|) of a link per tick, crossing to the next site whenever its accumulated fraction reaches one. Its fractional position is retained. The register updates first or last according to one fixed convention. This routing step is invertible on a periodic path of known direction.

Every fixed-length path is eventually completed because the harmonic tail diverges. Starting at tick n, at most B/(1+n) links can be traversed during the next B ticks. For any fixed B, late enough emissions therefore miss that deadline. The measured delays grow without bound. Replacing the advance by 1/(1+|x|)² leaves a finite tail and eventually prevents a full traversal. Both systems have fixed connectivity. Both store unbounded information in the register or in its required precision. This is a mathematical distinction, not a cosmological mechanism. The register explicitly encodes age.

## Counting states and pressure

In ordinary equilibrium with fixed constituents, let S = k_B ln W(E,V) and positive temperature T. The thermodynamic identity dE = T dS − p dV gives p = T(∂S/∂V) at fixed E. Increasing the accessible state count with V at fixed E gives a **positive** contribution. For a simple example with an energy cost εV, write S(E,V) = S₀(E−εV,V). Differentiating gives p = p₀−ε. One needs an energy or stress law to get the second term. If new degrees of freedom carry a chemical potential, also specify which numbers are held fixed and the work of supplying them.

The autonomous scalar illustrates this distinction. Its potential contributes negatively to its longitudinal stress, identically at opposite displacements of the same magnitude. The reversal coefficient m = 1+φ distinguishes the two signs. In the [matched experiment](radar_results.json) the initial scalar stress is identical, and the radar curvatures have opposite signs. The measurement involves material clocks, not a three-dimensional gravitational acceleration law.
