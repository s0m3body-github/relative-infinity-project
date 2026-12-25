# Finite mathematics at Relative Infinity™

**Working research notes · v0.1 baseline with dated follow-ups**
**Terminology updated 25 December 2026**

Can a finite calculation predict every observation allowed by a specified set of physical resources? This part of the [Relative Infinity research programme](../../README.md) asks when we can replace an infinite mathematical description with a finite construction and prove an error bound for each allowed reading.

These exploratory notes define observational equivalence, construct finite examples and identify which physical resource limits remain unknown. The general question remains open.

**25 December 2026 · [From distributed records to one observer](../../synthesis/consolidation/world/relational/observer/collection.md).** A fixed question can require far fewer threshold channels than a later choice of query. For a finite catalogue, changing the downstream physical task changes which partially written records already suffice. The [isolation test](../../simulator/observation.md#when-does-one-observer-have-enough-information) separates distributed accessibility, retained sufficiency, decision and action.

**25 December 2026 · [Calibration, time and the cost of prediction](../../synthesis/consolidation/world/relational/observer/cost.md).** Allow a continuum of constant writer gains and one initial message. For the registered binary decision and stopping horizon $H$, the number of messages grows as $\Theta(H^2)$ and the number of shared predictive states as $\Theta(H^3)$. On a restricted catalogue the [time bound](../../synthesis/consolidation/world/relational/observer/cost-time.md) relates velocity precision, sampling error, waiting and the remaining information deficit. These are conditional statements about a specified classical experiment.

**25 December 2026 · [Finite at each deadline, unbounded over deadlines](../../synthesis/consolidation/world/relational/observer/writer.md).** A repeated, exactly calibrated irrational rotation followed by one mechanical decision needs a number of predictive states of order the horizon. For rational rotation the reduced denominator is exact. Missing calibration can prevent a guaranteed decision at 36 writes. The [simulator contract](../../simulator/predictive-states.md) separates these results and revisits Akhtman's version 2. A finite answer to one query need not furnish a complete physical description.

**25 December 2026 · [A minimal finite reader](../../synthesis/consolidation/world/relational/observer/finite-reader.md).** Three states suffice to predict one binary output for every finite string of reads and clears in a continuous Hamiltonian model under bounded preparation errors. Three are also necessary if all retained label information counts. The linked discussion compares Yosef Akhtman's finite and periodic foundations with this operational question. Changing the allowed disturbances or supplies changes the prediction problem.

---

## 1. Executive summary

### 1.1 The research question

Can we develop a mathematical framework that describes **every physically distinguishable phenomenon within specified finite physical bounds**, while never assuming a completed infinite mathematical collection as a foundation?

This asks for more than using finite computers to approximate ordinary mathematics. We want an **internally finitary theory**: mathematical objects, procedures, and accuracy certificates should be expressible and justified by finite constructions. The bounds are not to be arbitrary engineering choices; they should be parameters representing physical limitations on possible observation, even if their actual values are currently unknown.

### 1.2 How much detail is enough?

Fix the observable, the measurement protocol, the available resources and the allowed error. A finite size bound is sufficient if a proof shows that the resulting representation meets the error criterion for every allowed observation.

For example, a model with a million elements might suffice for one detector. A second detector that resolves finer detail could require a larger model. Each bound needs its own justification. The broader aim is a construction that works for arbitrary admissible finite resource limits.

### 1.3 The thesis, in two distinct parts

**Physical hypothesis (assumed for the project):** The parameters required to bound physically possible observations can be taken as finite (upper bounds) or strictly positive (minimum distinguishable scales). We do **not** yet know their ultimate values or that every such bound exists.

**Mathematical objective (to investigate):** For every allowable finite assignment of those parameters, construct a finite mathematical description and a finite certificate that its predictions satisfy the specified observational equivalence criterion.

These are **conditional** claims. The formal construction should work with arbitrary admissible finite parameters rather than importing numerical “fundamental constants” we have not established. If reality were shown to require an unbounded parameter in a way inconsistent with the physical hypothesis, that physical hypothesis would be falsified; some bounded mathematical applications could still remain valid.

### 1.4 Current status

Ordinary finite-element methods already give finite numerical approximations to continuum problems under suitable convergence conditions. One question here is how much information a particular clock needs when its physical law is supplied. For a regular four-sector boundary, proper-time matter and a signed-angle Regge action, a quadratic in mass gives the time-refined clock reading within 0.000174 calibrated units. This bound applies throughout the stated load range. The separate physical question is whether one finite exchange law determines the geometry, material motion and signal from initial and boundary data. A numerical refinement bound alone leaves that question open. [Numerical GR in practice](https://arxiv.org/abs/2410.00265) · [Clock assumptions and shape control](../local_dynamics/free_clock/blocking/README.md)

A new stationary clock has an exact stopping rule. One empty-network response is sufficient for a co-located source and clock under every subdivision of a uniform unloaded tube. For a signal traversing a nonuniform load, a rational interval bounds all finer travel times. The observable and its preparation determine which certificate applies. [Clock and light-time bounds](../local_dynamics/contact_clock/derivation.md#what-a-signal-uses)

- We have an agreed conceptual target and a provisional set of physical parameters.
- We have implemented finite rational interval arithmetic methods for exponential-like calculations, logarithm-like calculations, and finite-difference derivative surrogates.
- We have built finite computations and certificates for the Curie–Weiss mean-field magnet, including the critical region.
- An atomic electric-dipole photon now gives a constructive finite example for every ideal binary polarization analyzer at one selected collision bin. The scattering input to that calculation has an open truncation error. [Protocol, tolerance and proof](../../quantum/electron_current/collision_light/derivation.md#what-can-be-discarded-after-the-collision)
- We have a **candidate general finite-size bound** for one particular magnetization-threshold observable; its Python implementation passes its included exact-rational checks, but the proof **needs independent mathematical review** before any claim of a verified theorem or novelty.
- We have **not** shown a complete relative-infinity formulation of a physical theory, all observables, quantum field theory, gravity, or all of physics.
- Several mathematical programmes address related questions. Section 12 reviews earlier uses of the phrase “relative infinity” and work on finite constructions and observational equivalence.

---

## 2. How we arrived here: mathematical truth, axioms, and physical reality

### 2.1 The original undecidability question

We started by asking whether a mathematical proposition could be impossible to prove, while also having no discoverable counterexample.

The answer depends on the formal system. Gödel's incompleteness results show that sufficiently expressive, effectively specified consistent systems cannot prove every arithmetical truth. This does **not** mean that a statement is absolutely unprovable under every possible extension. A statement may be independent of a **particular** axiom system.

Important examples discussed:

- **Goodstein's theorem:** A statement about explicitly generated finite integer sequences, true in standard natural-number arithmetic but not provable in first-order Peano arithmetic, though provable with stronger methods.
- **Continuum hypothesis:** Independent of the usual ZFC axioms of set theory, assuming consistency.
- **Halting problem:** No single algorithm decides halting for every arbitrary program and input. This algorithmic undecidability is different from independence of an individual proposition from a particular theory.

The distinction that matters for this project: a finite *instance* of an operation can be calculable even when a claim about **all possible instances without a finite bound** is not decidable by a general algorithm.

### 2.2 Could extraterrestrial civilizations choose incompatible mathematics?

A different civilization might choose different set-theoretic assumptions, logics, or methods of proof. Human examples include Euclidean versus non-Euclidean geometry, intuitionistic versus classical logic, the axiom of choice, and different approaches to infinity.

But **internal logical consistency is not sufficient for a theory to describe physical reality**. Two systems that make predictions about the same observable phenomena are constrained by the same experiments, regardless of their axioms.

This led to a crucial proposed distinction:

1. Mathematics constrained by directly observable structure.
2. Mathematical structures introduced through abstraction, which may be useful without every assumption having a physically instantiated counterpart.

These categories can overlap. Formal axioms can also be used to describe experimentally grounded relationships.

### 2.3 The prime-number example

If distinguishable stable objects can be counted, grouped, and rearranged into equally sized rows and columns, prime and composite quantities emerge from finite tests. For example, thirteen objects cannot form a nontrivial rectangle with both dimensions greater than one; twelve can.

The point is **not** that no logical assumptions are involved. Stable object identity, cardinality under rearrangement, and the behavior of grouping are assumptions about the physical model. Rather, these assumptions are directly testable in ordinary finite examples and appear independent of human symbol choices.

A nonhuman civilization investigating ordinary discrete collections and multiplication would agree on prime/composite status for the finite numbers it could examine, even if its broader mathematical foundations differed.

This does not, by itself, physically establish infinitely many natural numbers or all number-theoretic theorems.

### 2.4 Axioms that exceed direct finite observation

We discussed particularly clear cases:

- **Axiom of infinity:** asserts an infinite set in standard set theory; finite counting experiments alone do not establish a completed infinite collection.
- **Axiom of choice:** has consequences for arbitrary infinite families; its independence from ZF shows genuine foundational choice.
- **Continuum hypothesis:** an independent question about sizes of infinite sets.
- **Excluded middle in classical logic:** rejected without qualification in certain constructive approaches to proofs.

These are not thereby *false*, and it has not been shown that they are forever irrelevant to physical reality. The narrower statement is that **finite observations do not uniquely compel their adoption**.

### 2.5 Is physical infinity ruled out?

No. Existing theories permit infinitely extended space, a continuous spacetime model, and potentially unbounded cosmic time. None of those possibilities has been established to be a physically completed infinity.

In general relativity, a distant observer's Schwarzschild time coordinate diverges as an infalling object approaches a black hole's event horizon; the falling observer crosses the horizon in **finite proper time**. This is a useful caution that a coordinate infinity is not automatically an observer-independent physical infinity.

A thought about infinity is physically instantiated in a brain or computer; that establishes the **physical existence of a representation**, not the existence of an infinite physical collection represented by it.

These points motivated treating the existence of physical infinity as open, rather than presuming either answer.

---

## 3. Why Einstein's relativity was a useful analogy — and its limits

The methodological analogy is that Einstein questioned an inherited absolute structure and searched for laws invariant under changes of description. Our question is whether mathematical predictions that apply to physical observations can be made independent of assuming an **absolute infinity**.

We explicitly clarified that the proposal is **not** to prohibit infinite mathematics or to insist that all mathematics must become finitary. Rather:

> Identify which aspects of mathematical theories genuinely depend on absolute infinity, then determine whether those aspects are needed for any physically distinguishable prediction.

Those that are not needed remain legitimate additional mathematics, but are not necessary foundations for physical description under the project hypothesis.

**Limit of the analogy:** Different coordinates in general relativity can represent the *same* physical situation. Changing the finite size of a mathematical model generally changes its predictions. Equivalence must be **proved, for a defined observation class and tolerance**; it does not follow merely from the change of representation.

---

## 4. Observational equivalence: the central criterion

### 4.1 From user-selected numerical accuracy to limits of physical observation

A key refinement was to reject arbitrary engineering precision as the ultimate criterion. Instead, accuracy should be tied to what an observer **could physically distinguish**, subject to universal physical restrictions, not to what today's laboratories happen to achieve.

The ultimate observation limits are currently unknown. So we carry them as **finite parameters** and require the framework to operate for any admissible finite values.

A gravitational example now specifies exactly which finite record is preserved. Two initial accelerations and both central echoes of two weak spherical bodies require five independent numbers. For one bounded family, 80 bits suffice for the three interior numbers at a stated accuracy. An internal falling probe distinguishes bodies that this encoding identifies. The gradiometer and eclipse records test finite approximations to actual measurements. [Two bodies, one clock and the measured limits](two_body_echo/README.md)

For one emitted electric-dipole photon at a resolved scattering angle, the allowed protocol chooses any ideal binary polarization analyzer, even after the state is encoded. Twenty-four bits suffice to preserve each conditional probability to 0.00340 absolute error. Brightness, beam preparation and repeated trials have their own error budgets. A different certificate bounds a relative rate error over an 8.11 ps emission window. Agreement with the collision data in one finite basis leaves the error from omitted atomic channels open. [Photon encoding and finite-time proof](../../quantum/electron_current/collision_light/derivation.md) · [Measurements and failed ratios](../../quantum/electron_current/collision_light/README.md)

### 4.2 Operational definition — proposed

Let:

- \(B\) denote a set of finite physical-resource and distinguishability parameters;
- \(\mathcal P_B\) denote the observation protocols allowed under \(B\);
- \(M\) denote a finite mathematical model;
- \(Q\) denote a reference description (which might use conventional infinite mathematics);
- \(d_P(M,Q)\) measure discrepancy in the predictions accessible through protocol \(P\);
- \(\varepsilon\) or \(\delta\) be an explicit bound on distinguishable error or detection risk.

A candidate criterion is

\[
\forall P\in\mathcal P_B,\qquad d_P(M,Q)\leq\varepsilon_P.
\]

For stochastic predictions we might instead ask that **no allowed test** distinguishes the distributions with advantage greater than \(\delta\), or that a specified discrepancy occurs with probability at most \(\delta\).

This requires care: a guaranteed **pointwise** error, a probability of detection, and a statistical distance between distributions are not interchangeable. Future formalization must specify which applies.

### 4.3 The key constructive quantifier order

A suggested research target is:

\[
\boxed{\begin{gathered}
\text{For every admissible finite }B\text{ and specified observable class }\mathcal O_B,\\
\text{a terminating procedure constructs a finite }M_B\\
\text{and a finite, checkable certificate of observational adequacy.}
\end{gathered}}
\]

Crucially, the **finite model may depend on the observational bounds**. We are *not* claiming there is one universal fixed number large enough for every possible experiment.

We should distinguish two versions:

- **Reference-theory equivalence:** the finite model reproduces predictions of a chosen classical/continuum theory under given conditions.
- **Physical adequacy:** the finite model correctly describes actual observations. This also requires empirical validation; matching a conventional mathematical model is not itself sufficient.

### 4.4 Why bounded halting was a useful conceptual example

The unbounded halting question (“will this program **ever** stop?”) is undecidable in general. The bounded version (“will it stop within \(N\) steps?”) is exactly decidable by finitely many steps.

This shows that **changing the scope of the question** can replace an undecidable global demand with a decided finite question. It does not solve the original unbounded question. The broader research challenge is deciding which **bounded questions** suffice for the observable physical world.

### 4.5 A warning about repeated measurements

If a finite model gives a nonzero chance of an event forbidden in an ideal infinite model, arbitrarily many independent observations can eventually reveal the difference with high probability. For single-trial detection probability \(p_N>0\), after \(R\) independent trials:

\[
\Pr(\text{at least one detection})=1-(1-p_N)^R.
\]

Hence fixed-size equivalence cannot generally survive **unlimited independent testing**. A finite observation horizon and limits on resources/parallelism provide a way to define a finite collection of allowed tests; merely imposing a finite time \(T\) does not alone establish every needed bound.

---

## 5. Provisional fundamental physical parameters

The agreed starting set is intentionally small and **symbolic**:

| Symbol | Provisional meaning | Assumed mathematical condition | Caveat |
|---|---|---|---|
| \(T\) | Maximum time horizon relevant to an observation protocol | finite positive | Not a claim that the universe ends at \(T\) |
| \(R\) | Accessible spatial extent/region | finite positive | May include initial apparatus; light travel alone need not determine it |
| \(E\) | Available energy/resource budget | finite positive | Its effect on distinguishability is theory-dependent |
| \(\eta\) | Minimum physically distinguishable change or relevant resolution | strictly positive | May need multiple observables/units, not one universal scalar |

These are **not measured values** and are **not yet established as four independent fundamental constants**. The approach is to leave their values unspecified, derive dependencies when physically justified, and minimize the number of independent parameters.

### 5.1 Parameter reduction agenda

Potential relations include:

- **Causal reach:** signal propagation at speed at most \(c\) places bounds on what distant events can affect an observer during \(T\), given initial conditions and geometry.
- **Quantum speed limits:** changes between distinguishable states can be bounded in terms of specified energy characteristics, though not by one universal time minimum independent of resources.
- **Information/entropy/resource bounds:** some physical settings admit finite information bounds (often subject to assumptions about gravity, localization, energy, and other conditions).

We must **derive**, not assume, that any of these eliminates another parameter.

### 5.2 Explicit example: finite number of sequential/parallel measurements

If an observation occupies at least \(\tau>0\), no more than \(P\) observations can proceed simultaneously, and the horizon is \(T<\infty\), then in a simple schedule

\[
R_{\max}=P\left\lfloor\frac{T}{\tau}\right\rfloor.
\]

This is a **conditional arithmetic bound**, not a discovery of a universal minimum measurement time. Any claim that \(\tau\) follows from fundamental physics must be separately established.

### 5.3 A necessary caution

A finite time window is not always enough to make a system finite-state or all its observables decidable. Infinite-dimensional state spaces, unbounded precision, unbounded initially accessible information, or noncomputable dynamical inputs are possible in mathematical models. The project must explicitly constrain or resolve these issues rather than assuming they disappear.

---

## 6. The parallel mathematical program: finitary foundations

We agreed to build physical-parameter analysis **and** mathematics together. Otherwise, ordinary infinite analysis could silently enter every claim to have eliminated infinity.

### 6.1 Proposed allowed computational objects

First-stage primitives:

1. Finite written expressions and finite proofs.
2. Integers and rational numbers with finite representations.
3. Exact rational arithmetic and decidable rational comparisons.
4. Finite sums, products, binomial coefficients, and polynomials.
5. Finite induction and algorithms with explicit finite termination arguments.
6. Certified rational intervals for quantities not represented exactly.

We have not fixed the ultimate formal logic. **Primitive recursive arithmetic**, bounded arithmetic, constructive type theories, and finitistic proof theories are relevant candidates, but are not identical. Choosing one and formalizing the proofs is future work.

**Important distinction:** a formula that holds for *any supplied finite input* still has a universal proof schema. It need not assume a completed infinite set as an object, but its exact logical status depends on the selected formal theory. And mathematically finite integer arithmetic may require more digits or physical storage than exist in the observable universe: **formal termination and physical executability are different requirements**.

### 6.2 Certified rational intervals

A computed object is an interval \([L,U]\) with \(L,U\in\mathbb Q\) and \(L\le U\), whose width is a certified error budget.

Typical finite interval operations:

- Addition: \([a,b]+[c,d]=[a+c,b+d]\).
- Multiplication: the interval from the smallest to the largest of \(ac,ad,bc,bd\).
- Reciprocal: \([a,b]^{-1}=[1/b,1/a]\), provided \(0<a\le b\) (other sign cases must be handled appropriately).
- More complicated operations: combine finite rational enclosures with explicit error propagation.

This is a **proof-carrying computation**: the output is a result plus an auditable finite guarantee, not just a floating-point estimate.

---

## 7. Exponential module: a general finitary construction

### 7.1 Finite definition

For nonnegative rational \(x\), define the polynomial

\[
S_n(x)=\sum_{j=0}^{n}\frac{x^j}{j!}.
\]

No infinite series is needed to **define** any \(S_n\).

If \(n+2>x\), define the rational residual bound

\[
r_n(x)=\frac{x^{n+1}}{(n+1)!}\,\frac{1}{1-x/(n+2)}.
\]

For every finite \(h\ge0\), finite term-ratio inequalities give

\[
0\le S_{n+h}(x)-S_n(x)\le r_n(x).
\]

Thus \([S_n(x), S_n(x)+r_n(x)]\) encloses **all later finite polynomial refinements**. The bound follows from finite algebra and finite geometric sums. No *completed* sum is required.

For negative rational arguments, use the reciprocal of the positive-argument interval. For large positive inputs, optional finite range reduction and repeated squaring improve performance.

The module accepts \(x\in\mathbb Q\) and \(\varepsilon\in\mathbb Q_{>0}\), then increases finite \(n\) until the certified width is at most \(\varepsilon\).

### 7.2 Finite precision-qualified addition law

Classical analysis uses \(e^{x+y}=e^xe^y\). Our corresponding finite statement, for \(x,y\ge0\), is

\[
0\le S_n(x)S_n(y)-S_n(x+y)\le r_n(x+y).
\]

The lower inequality comes from grouping polynomial terms by total degree using the finite binomial theorem; the upper one from

\[
S_n(x+y)\le S_n(x)S_n(y)\le S_{2n}(x+y).
\]

Given any rational tolerance, choosing \(n\) with \(r_n(x+y)\le\varepsilon\) certifies the approximate addition identity. Signed arguments require interval inversion/composition and separate bookkeeping.

### 7.3 Concrete tested examples

| Example | Exact-rational certified result (decimal shown for readability) |
|---|---|
| Exponential-like value at \(x=1/8\) | \([1.133148193359375,\ 1.133148453083444\ldots]\), width \(<10^{-6}\) |
| Addition law \(x=y=1/8\), \(n=5\) | Actual finite polynomial discrepancy about \(3.393584888\times10^{-7}\) |
| Addition certificate, same case | Upper bound about \(3.516428755\times10^{-7}\) |

**Scope:** These certificates constrain the *family of finite polynomials*. Their agreement with the classical exponential is a separate external theorem unless we specify a new internal notion of value and equivalence. Calling this a completed replacement for the real exponential would currently overstate the result.

---

## 8. Logarithms and finite differentiation

### 8.1 Logarithm-like finite approximation

For rational \(z>0\), put \(y=(z-1)/(z+1)\). After finite range reduction to an appropriate nonnegative \(y\le1/3\), define

\[
L_m(z)=2\sum_{j=0}^{m-1}\frac{y^{2j+1}}{2j+1}.
\]

The absolute contribution of all further finite refinements is bounded by

\[
B_m=\frac{2|y|^{2m+1}}{(2m+1)(1-y^2)}.
\]

For \(z<1\), the implementation uses the negative of the corresponding reciprocal's result. For larger \(z\), it reduces by powers of two using finite rational calculations.

A tested interval for the classical benchmark \(\log2\), with six terms, was approximately

\[
[0.693147073760,\ 0.693147182318].
\]

Again, the internal assertion is a finite enclosure for later **finite refinements**; identification with a classical real logarithm is not silently assumed.

### 8.2 Finite-difference derivative surrogate

For nonnegative rational \(x\), finite rational \(h>0\), and polynomial order \(n\), define

\[
D_{n,h}(x)=\frac{S_n(x+h)-S_n(x)}{h}.
\]

One implemented bound, for \(0<h\le1/2\) and appropriate \(n\), is

\[
\left|D_{n,h}(x)-S_n(x)\right|
\le
\frac{S_n(x)h}{2(1-h/3)}+\frac{r_n(x+h)}{h}.
\]

At \(x=1/8\), with \(h=1/2048\) and \(n=5\), the checked difference was about \(0.000276436\), bounded by about \(0.000288003\).

**Caveat:** This is a finite secant or derivative **surrogate**; it is not yet a complete finite theory of derivatives, differential equations, or calculus.

---

## 9. First physical test: the Curie–Weiss magnet

### 9.1 Why we selected it

We considered quantum field theory, quantum entanglement, general relativity, and critical phase transitions as possible stress tests. We selected **critical magnetism** first because the finite model is elementary while the conventional infinite-system limit exhibits a genuine nonanalytic phase-transition structure.

The crucial issue is to tell apart **(i) a mathematically singular infinite-volume description** and **(ii) what any bounded observer could actually distinguish in a finite sample**.

### 9.2 Finite equilibrium model

Take \(N\) binary spins \(s_i\in\{-1,+1\}\) and total magnetization \(S=\sum_{i=1}^{N}s_i\). In the conventional zero-field Curie–Weiss equilibrium model the weight associated with \(S\) is proportional to \(\exp(\alpha S^2/(2N))\), where \(\alpha=J/(k_B T_{\mathrm{temp}})\).

Writing \(q=\exp(\alpha/(2N))\) **externally**, the finite partition function and threshold event are

\[
Z_N(q)=\sum_{k=0}^{N}\binom Nk q^{(2k-N)^2},
\]

\[
P_N(a;q)=\frac{\displaystyle\sum_{|2k-N|\ge Na}\binom Nk q^{(2k-N)^2}}{Z_N(q)}.
\]

For every specified positive integer \(N\) and rational \(q>0\), these are **finite exact rational** calculations. When matching the conventional thermal parameter, we replace the exponential by the certified finite interval from Section 7 and propagate it through the probability calculation.

### 9.3 Four-spin exact example

For \(N=4\),

\[
Z_4(q)=6+8q^4+2q^{16}
\]

and, for threshold \(a=1/2\),

\[
P_4=\frac{8q^4+2q^{16}}{6+8q^4+2q^{16}}
=1-\frac6{Z_4(q)}.
\]

At the conventional critical parameter \(\alpha=1\), \(q=\exp(1/8)\). Feeding the finite exponential enclosure into this monotonically increasing rational function gave a tested probability interval

\[
0.823362208923\lesssim P_4\lesssim0.823362553631.
\]

This is a **finite rational certificate of a four-spin probability**, not yet a demonstration about every observable of an infinite magnet.

### 9.4 Arbitrary finite size

Toolkit v0.4 uses integer combinatorial coefficients and **outward-rounded fixed-point arithmetic** to produce rational lower and upper bounds on the threshold probability for any specified finite \(N\), rational \(a\), and positive tolerance. The direct exact-power method had become computationally expensive as \(N\) grew; the fixed-point technique improved practicality without giving up certified enclosures.

A tested example at the conventional critical parameter:

| Protocol | Tested bound |
|---|---|
| \(N=144\) spins | finite size |
| Threshold \(a=0.75\) | magnetization magnitude at least 75% |
| \(R=10\) observations | finite trial count |
| Upper bound per trial | \(0.000685347266419\ldots\) |
| Union-bound detection risk over ten trials | \(0.00685347266419\ldots\), or about **0.68535%** |
| Target risk | 1% |

This is a **sufficient example**, not the minimal size and not a physical determination of a fundamental observational limit.

### 9.5 Criticality and why the hardest case matters

At the Curie–Weiss critical point, conventional results give typical fluctuations \(|S/N|\) on the scale \(N^{-1/4}\), slower than ordinary \(N^{-1/2}\) fluctuations away from the critical point. Finite systems vary smoothly; nonanalytic behavior arises in the idealized infinite-system limit.

We intentionally chose the critical point as a potentially difficult counterexample. A successful finite-size bound for **one** observable does not settle critical phenomena as a whole. Correlations, fluctuation distributions, response functions, time evolution, and other possible observations still require separate consideration.

---

## 10. Candidate general critical-magnet bound (v0.5)

**Status: Candidate proof in an exploratory code file; tests pass, but independent proof review and formalization are outstanding. This is not an established original research theorem.**

The v0.5 construction introduces the *rational-weight proxy*

\[
q_N=\frac{2N}{2N-1},\qquad N\ge2.
\]

This is a rational upper comparison parameter for the conventional critical value \(\exp(1/(2N))\), **not the identical parameter**. This distinction must remain explicit whenever transferring a bound to the conventional Curie–Weiss model.

The candidate result is that, for the equilibrium zero-field proxy and \(N\ge10\),

\[
\boxed{\Pr\!\left(\frac{|S|}{N}\ge a\right)\le \frac{10}{Na^4}}
\qquad (0<a\le1).
\]

An ingredient is a fourth-moment estimate

\[
\mathbb E\!\left[\left(\frac SN\right)^4\right]\le\frac{10}{N}.
\]

A proposed tighter intermediate bound is

\[
\mathbb E\!\left[\left(\frac SN\right)^4\right]
\le \frac{5(N+1+1/N)}{N(N-4)},\qquad N\ge5.
\]

Using a finite union bound for \(R\) trials—independence is not needed for the union bound if the stated marginal bounds hold—the candidate sufficient choice is

\[
\boxed{
N_{\rm required}(a,R,\delta)
=\max\!\left(10,\left\lceil\frac{10R}{\delta a^4}\right\rceil\right),
}
\]

for \(a\in\mathbb Q\cap(0,1]\), integer \(R\ge1\), and rational \(0<\delta\le1\).

For \(a=3/4\), \(R=10\), \(\delta=0.01\), this bound returns

\[
N_{\rm required}=31{,}605.
\]

The much smaller previously tested size of **144** addresses the same numerical observational threshold in the conventional finite model using tighter direct calculation. **31,605 is only a conservative analytic candidate guarantee**; the two figures should not be confused.

### 10.1 Proof outline to check independently

The v0.5 file proposes these steps:

1. Conditional spin bias given a sum \(r\) of the other spins is \((q_N^{4r}-1)/(q_N^{4r}+1)\).
2. A finite polynomial inequality bounds the bias by a cubic expression (for the stated finite range).
3. Finite algebraic identities for sums of \((S-s_i)^2\) and \((S-s_i)^4\) give a fourth-moment upper bound.
4. Since an event with \(|S/N|\ge a\) contributes at least \(a^4\) to the fourth moment, a finite nonnegative-sum argument yields the one-trial tail bound.
5. A finite union bound extends the result to \(R\) trials.

The included code checks the polynomial identity using exact rational arithmetic and enumerates several smaller finite systems. **These tests are not a replacement for a complete human-reviewed proof, formal proof assistant verification, or a peer-reviewed result.** A later audit should also check the comparison from the rational proxy to the conventional critical model.

### 10.2 Why this is not a solution of the whole problem

The candidate theorem concerns the **single event** “magnetization magnitude crosses a specified threshold” in an equilibrium zero-field model. It is not a certificate for all measurable observables, all protocols, all time-dependent dynamics, arbitrary magnetic models, or the actual universe.

Even a rigorous proof of this bound would **not** demonstrate that absolute infinity is dispensable from the entirety of physical mathematics.

---

## 11. What we have learned, and what would falsify or limit the program

### 11.1 Positive results so far

- Finite observation protocols naturally produce **finite mathematical questions**.
- Several ubiquitous mathematical functions have **finite rational families with explicit, machine-checkable bounds on later finite refinements**.
- A classical physically motivated finite model can be evaluated with rational interval techniques, avoiding unverified floating-point rounding.
- Critical magnetization provides a difficult but tractable test in which explicit finite-size guarantees appear possible.

A falling clock gives a sharp resource bound across a family of experiments. Under a constant axial tide and a fixed maximum first-return time, eight bits encode enough of the field for the dimensionless two-return ratio to absolute error 0.001. A covering bound rules out seven bits. The encoder receives the field before the mirror spacing is chosen. A time-dependent tide can reproduce both exact returns and change the initial acceleration. [Protocol, encoder and counterexample](../local_dynamics/free_clock/README.md)

A laboratory gravity example quantifies the cost of forgetting the shape of the source. Two one-byte mass moments of the surveyed Hanford rotor bound the errors in its two measured force magnitudes below 0.167 and 0.137 pN. The leading complex waveforms exceed a 0.20 pN tolerance. A balanced source can also hide a whole extra linear pair force at every harmonic. Planetary closest approaches supply an observable for that freedom. [Force certificate and exact null](../../gravity/rotating_source/derivation.md) · [Measured planetary residuals](../../gravity/orbits/linear_tide/README.md)

### 11.2 Fundamental unresolved issues

1. **Axiom system:** Exactly which logic, induction, and recursion rules are permitted? Do the proposed general termination and existence proofs formalize within those rules?
2. **Internal semantics:** What exactly is the object represented by an ever-refinable family of rational intervals, without implicitly importing completed infinite sequences or classical real numbers?
3. **Physical observability:** Which finite resource bounds follow from actual physics, and what is the correct operational definition of distinguishability?
4. **Resources:** A finite algorithm can demand more time, memory, or energy than any physically realizable computer. Does the program require physical **implementation**, or only finite **description**?
5. **Uniformity:** Can one algorithm construct finite models for all finite observational parameters in the target class?
6. **Breadth:** Can the method preserve multiple observables, correlations, dynamical evolution, and adaptive experiments simultaneously?
7. **Agreement with reality:** Does a constructed finite theory predict real experiments, rather than merely mimic a chosen conventional idealization?
8. **Potential counterexample:** Is there a physically allowed bounded protocol whose predictions *provably* require an inherently infinitary construction in any appropriate finitary formal system?

### 11.3 What would count as a successful counterexample?

A convincing counterexample would have to do much more than point to an infinite expression in an existing theory. It would identify a **physically possible bounded observation** and show that no finite construction in the agreed formal framework can meet the stated equivalence criterion, despite the finite resource parameters.

Such an impossibility statement would itself depend on an explicit mathematical formalization. A negative result for one weak formal system would not automatically refute every conceivable finitary framework.

### 11.4 One important conceptual subtlety

A finite collection of recorded observations can usually be represented by finite data. That **does not automatically imply** there is a general finite, effective predictive theory for every physically possible future observation. General prediction, model construction, the range of allowed input states, and certification are stronger requirements.

---

## 12. Prior work, possible collaborators, and terminology

**Novelty assessment:** Finitary arithmetic, constructive analysis, interval arithmetic, certified computation, proof mining, finite-size scaling, and resource-bounded reasoning are well-established research areas. Our current implementation reuses ideas from those areas. Possible distinct value lies in a **single formal framework explicitly coupling observation-resource bounds, finitary semantics, and certified physical equivalence**. That contribution remains to be demonstrated by a new theorem and a careful literature comparison.

### 12.1 The term “relative infinity” has precedent

Reza Tavakol and Fabio Gironi used the term **relative infinity** in their preprint *The Infinite Turn and Speculative Explanations in Cosmology* (2016; subsequently published in *Foundations of Science* in 2017). Their discussion concerns infinity in physical and cosmological explanations.

- Preprint: https://arxiv.org/abs/1604.06773
- Publication record: https://philpapers.org/rec/TAVTIT

**Relative Infinity™** is the name and trademark of the research programme. Earlier uses of the phrase are part of the literature. Here we describe the mathematical quantities directly as model sizes, resource limits or error bounds.

### 12.2 Especially relevant existing research

- **Proof mining:** Extracting explicit finitary quantitative information from potentially infinitary mathematical arguments. Research and seminars at the Institute for Logic and Data Science: https://ilds.ro/research-projects/proof-mining-in-optimization-and-nonlinear-analysis/ and https://ilds.ro/proof-mining-seminar/
- **Certified real computation / constructive type theory:** Michal Konečný, Sewon Park, and Holger Thies, *Axiomatic Reals and Certified Efficient Exact Real Computation* (2021): https://research.aston.ac.uk/en/publications/axiomatic-reals-and-certified-efficient-exact-real-computation/
- **Verified exact computation:** *Computable Analysis for Verified Exact Real Computation* (2020): https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.FSTTCS.2020.50
- **Critical statistical mechanics:** Peter Eichelsbacher, *Stein’s Method and a Cubic Mean-Field Model* (2024), relevant to finite-size concentration and quartic critical behavior: https://link.springer.com/article/10.1007/s10955-024-03373-x
- **Ultrafinitism and finite probability:** Doron Zeilberger's work and lectures on ultrafinitistic probability: https://sites.math.rutgers.edu/~zeilberg/mamarim/mamarimhtml/UltraF.html

Other research directions noted: reverse mathematics, bounded arithmetic, computable analysis, proof assistants, information-theoretic resource bounds, and operational approaches to physics.

### 12.3 Collaboration strategy

Before approaching researchers, assemble a concise technical note with (i) precise definitions, (ii) selected formal axioms, (iii) a genuinely new or independently interesting theorem with its full checked proof, (iv) executable certificates, and (v) a candid comparison with the literature. Early expert review is particularly important for our candidate v0.5 bound and its claim of avoiding infinitary assumptions.

---

## 13. Current software artifacts

These were produced during the discussion and can accompany the Markdown document as reproducibility artifacts. They are **research prototypes**, not formally verified proof-assistant developments.

| File | Main content |
|---|---|
| `relative_infinity_exponential.py` | Initial finite exponential and addition-law certificates |
| `relative_infinity_toolkit_v02.py` | Exponential, logarithm, finite difference, four-spin critical probability |
| `relative_infinity_toolkit_v04.py` | Arbitrary-size finite magnet, fixed-point outward rounding |
| `relative_infinity_critical_theorem_v05.py` | Candidate analytic fourth-moment and general-size proof outline; exact-rational tests |

Reproducibility note: the four scripts were inspected and their included tests run in the current working environment while preparing this document. The scripts do **not** constitute proof that every claim in this note has been independently verified.

---

## 14. Proposed research roadmap

### Phase A — Foundations and reproducibility

- [ ] Choose a precise finitary proof system (or compare two candidates, such as primitive recursive arithmetic and a constructive proof assistant).
- [ ] Specify the semantics of a certified rational family without presupposing completed infinity.
- [ ] Extract formal proof obligations from the existing exponential, logarithm, and finite-difference modules.
- [ ] Add unit tests, property-based tests, independent calculations, and reproducible versioned artifacts.
- [ ] Invite independent review of the polynomial inequality and fourth-moment derivation in v0.5.

### Phase B — The first fully defined relative-infinity theorem

- [ ] Define **exactly** the allowed measurement protocol, including finite resources and statistical distinguishability.
- [ ] Define the observable family to be preserved.
- [ ] Prove that a terminating finite procedure returns the required model size and an appropriate error certificate for all allowed finite inputs.
- [ ] Check that the proof uses only the formally chosen axioms and primitives.
- [ ] Make the reference-model comparison separate from empirical adequacy.

### Phase C — Broader stress tests

- [ ] Extend magnetization to energy, fluctuations, correlations, response, and finite-time dynamics.
- [ ] Explore adaptive or sequential observations rather than only a fixed trial count.
- [ ] Test cases where conventional theories employ exact singularities or infinite dimensions.
- [ ] Explore statistical-mechanical critical phenomena, quantum correlations, quantum field theory, and global concepts in general relativity.
- [ ] Search deliberately for **counterexamples** before claiming broad universality.

### Phase D — Fundamental physical parameters

- [ ] Formalize the initial candidate set \((T,R,E,\eta)\) and its units/operational meaning.
- [ ] Test whether one bound can be derived from the others under specified physical assumptions.
- [ ] Keep assumptions explicit and seek a minimal independent parameter set.
- [ ] Distinguish mathematical finite bounds from bounds physically implementable within a universe.

### Phase E — External engagement

- [ ] Write a compact technical preprint after the core result is checked.
- [ ] Compare explicitly with Tavakol–Gironi, proof mining, constructive real computation, and critical mean-field research.
- [ ] Request feedback from suitable mathematical logic, certified computation, or mathematical physics groups.
- [ ] Evaluate venues for workshop discussions or informal research presentations.

---

## 15. Glossary and decisions to preserve

| Term | Working meaning |
|---|---|
| **Absolute infinity** | Completed infinite sets/structures or unbounded limits as foundational objects in conventional mathematical descriptions |
| **Sufficient model size** | A finite size proved adequate for the specified observations, resources and tolerance |
| **Certified finite approximation** | A finite computation accompanied by a checkable finite error guarantee |
| **Observational equivalence** | Inability of allowed physical protocols to distinguish specified predictions beyond a declared criterion |
| **Physical parameter** | An unknown but assumed finite/positive bound on physically possible observation or resources |
| **Reference model** | A theory—possibly using infinity—whose observable predictions serve as a mathematical comparison target |
| **Finitary formal system** | A precisely specified logic and collection of proof rules intended not to require completed infinite objects |
| **Physical adequacy** | Agreement with actual or physically possible observations, beyond agreement with a reference theory |

**Decisions already made**

- Use **Relative Infinity** for the programme. Name the quantity being bounded and state the measurement protocol.
- Do **not** prohibit or declare false the mathematics of actual infinity; aim to identify what physical observation truly requires.
- Treat unknown physical limits as **symbolic finite parameters** and try to minimize their independent number.
- Base equivalence on **physically possible distinction**, not merely today's instrument precision.
- Build the finitary mathematics **in parallel** with the physical parameter analysis.
- Prefer **the hardest plausible counterexample** when selecting test cases, while choosing a mathematically tractable first model.
- Reuse established mathematical research where possible; do not claim novelty for known numerical or logical techniques.
- Keep checked computations, candidate derivations, hypotheses, and conjectures clearly separated.

---

## 16. One-paragraph statement for prospective collaborators

> Our finite mathematics research at **Relative Infinity** asks which physical predictions can be made without assuming completed infinite objects. We seek constructions that take finite limits on observation time, accessible region, energy and distinguishability as inputs and return a finite model with a checkable error bound. We are testing exact rational calculations on the critical Curie–Weiss model. We have a candidate size bound for one observable. The general construction, the physical limits it requires and its novelty all remain open.

---

## 17. Matrix membrane benchmark

For a normalized spherical membrane represented by finite matrices, exact rank bounds are available for a coordinate-ordering observable and specified repeated binary measurements. Increasing the number of observations can reveal effects hidden in one reading at the same rank. A separate interaction calculation gives an exact finite-rank event and a shape-dependent force error. Both studies specify which physical scales are held fixed. The unrestricted quantum matrix dynamics and experimental identification of a membrane remain open. [Ordering observable and readout bounds](matrix_membrane/ordering.md) · [Interaction and event calculations](matrix_membrane/dynamics.md)

## 18. Changelog

- **2 December 2026.** Added the hydrogen photon as an explicit finite readout in `4 and linked the open collision-state calculation. [Follow-up handoff](../../repo/continuity/README.md)
- **v0.1 — 2026-11-24:** Consolidated the full conversation into a structured research working document. Reproduced existing code tests. Clarified the conditional physical hypothesis, the distinction between finite accuracy certificates and classical infinite objects, the difference between a rational critical proxy and the conventional Curie–Weiss parameter, and the need for independent proof review. Added verified literature starting points.

*End of working draft.*
