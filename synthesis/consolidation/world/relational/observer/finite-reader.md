# How many states predict every target decision?

**Relative Infinity™ · 25 December 2026 · [Question and forecast](finite-reader-protocol.md) · [Lifetime experiment](lifetime.md) · [Evidence](lifetime-runs.md)**

**Three states are necessary and sufficient for one specified prediction task.** The bodies have continuous positions, momenta and complex amplitudes. An external predictor can discard nearly all of that detail if it only has to report which targets move for a train of slow reads and clears. A single additional physical operation can invalidate the reduction.

## The task

Keep one old label from 0 to 17. Start the auxiliary empty. Supply any finite sequence of two operations through the same permanent contacts as in the [stationary memory experiment](isolation.md). A read brings an energized source, an empty collector and a fresh target. A clear brings an empty carrier. Allow separated operations, including repeated or missed clearings. Use exact probe speeds $1/3$, matched frequencies and real, phase-aligned operating modes. The old active actions each have ±1% uncertainty. Each probe pair may independently have a common offset up to ±0.001. Allow either row below.

| Unknown initial primary phase | Speed error of each clearer |
|---:|---:|
| ±0.030° | ±0.30% |
| ±0.045° | ±0.02% |

No environmental kicks, relayed supplies, reversals or dark sources. The only output is the binary outgoing target decision. The predictor starts in the equivalence class of the initial physical state. All information it retains, including any label information, counts towards its state. It then receives only the operation stream. This is a description for checking the world. The physical apparatus receives no state name or label.

| Predictive state | Output on read | State after read | State after clear |
|---|---|---|---|
| A, zero | Moves | A | A |
| B, nonzero and ready | Stays still | C | B |
| C, nonzero with retained excitation | Moves | C | B |

A or B is initial. A clear has no output. In particular **motion alone does not establish zero**. Clearing first makes that question answerable again under the stated assumptions.

## Why this holds for every finite train

Let $U$ be the complete real rotation for one read. Order the coordinates as source, auxiliary and collector. Use $a=U_{31}$, $b=U_{21}=U_{32}$, $r=U_{22}$ and normalize the incoming auxiliary amplitude to $h=H/\sqrt{2}$. The normalized outgoing auxiliary and collector are

$$h'=b+rh,\qquad c=a+bh,\qquad N_C=2c^2.$$

The [reflection argument](lifetime.md) gives $b^2=(1-a)(1-r)$. The following bounds work for **each** allowed read, so the coefficients may change on the next one.

### Bound the error from changing the order of two rotations

The [position intervals](observer-reliability.json) give effective displacement $d\le0.428475<0.43$. If $d\le0$ the collector goes first. Since each complete exchange rotates through $3\pi/2$, the disjoint map is $U_0(S,H,C)=(C,-S,-H)$.

For positive $d$, put $L=2d$ and $p(u)=(3\pi/2)\sin^2(\pi u/2)$ on $[0,L]$. Write $P(u)=\int_0^u p(x)\,dx$. The collector rate is $p(L-u)$. Reorder the two streams of elementary rotations so that the collector goes first. The two unit generators act in adjacent coordinate planes and their commutator has operator norm one. Swapping rotations of nonnegative angles $x,y$ costs at most $xy$ in operator norm. This follows by integrating the conjugated commutator over the angle rectangle, since the factors on either side are orthogonal. Telescope the swaps on a time partition and take its mesh to zero. Only source rotations preceding a collector rotation cost anything. Thus

$$
\|U-U_0\|_2\le\int_0^L p(u)P(L-u)\,du
\le\frac{\pi^6d^6}{20}<0.31 .
$$

The second inequality uses $\sin x\le x$ on the contact edge. Consequently $|a|,|r|<0.31$. Both first columns are unit vectors and their distance is at most 0.31, giving $b\le-1+0.31^2/2<-0.95$. This already suffices for the [original no-clearing prediction](reuse-failure-protocol.md). To include arbitrary imperfect clearings we use a sharper one-sided bound on $r$.

### Control the sign of the retained amplitude

For a unit source and an empty auxiliary the source amplitude $S(u)$ is at least $\cos P(u)$. Indeed $|S'|\le p\sqrt{1-S^2}$ by norm conservation, so the angular departure from the source axis cannot exceed $P$. The [overlap formula](isolation.md) gives $a=\int p(u) S(u)\sin P(L-u)\,du$. Because $P(L)<2.4<\pi$, only negative $S$ can give a negative contribution. That requires $P(u)>\pi/2$, hence $u>0.75$ since $P(0.75)<1.5$. The remaining length is below 0.11. The negative contribution has magnitude bounded by

$$
(2.4-1.5)P(0.11)\le0.9\pi^3(0.11)^3/8<0.01 .
$$

Therefore $a>-0.01$ and $r=1-b^2/(1-a)<1-0.95^2/1.01<0.11$.

Start with $h=0$. If $-1.13\le h\le0.006$, the bounds on $b,r$ give

$$
-1.13<-1-\max(1.13\cdot0.11,0.006\cdot0.31)
\le h'\le -0.95+1.13\cdot0.31<-0.59 .
$$

A following read without a clear therefore obtains $c>0.95\cdot0.59-0.31$. Its action exceeds 0.1255, strictly above $1/24$ for **every** label. This establishes persistent wrong answers on the nonzero labels when no clearing occurs, even under varying placement.

A clear with $|u-1|\le\delta$ gives

$$
|h_{\rm after}|\le1.13|\cos(\pi/(2u))|
\le1.13\frac{\pi\delta}{2(1-\delta)}.
$$

This is below 0.006 in both rows and stays that small through any extra clears. Multiplying by $\sqrt2$ gives the physical residual amplitude. It is below the respective [decision tolerances](lifetime.md) 0.00775995 and 0.0006074. The next read is reliable. This proves closure of the interval and the entire table by induction.

### Why two states fail

All three histories are reachable. A single read distinguishes A from B and B from C. A clear followed by a read distinguishes A from C. If a deterministic predictor merged any pair, it would have to give identical answers to one of these distinguishing continuations. It would be wrong on one history. This lower bound counts all retained state. Giving the predictor a permanent free label or restricting all experiments to one initial label changes the problem.

The [computation](finite_reader.py) checks the scalar inequalities with rational bounds and all 2,047 operation strings of length at most ten, including the empty string, for each of 18 labels and two error regimes. These 73,692 checks use selected endpoints. The proof covers the intervening values and arbitrary finite lengths. A separate set of 36 simultaneous Hamiltonian integrations used the fixed operation string `CRRCCRRCR`, where C clears and R reads. The outputs were `11111` for zero and `01010` for nonzero. The largest target speed error was below $1.53\times10^{-10}$. [Results](observer-finite-reader.json)

## Relation to finite mathematics

**Follow-up.** The [preparation-inclusive experiment](writer.md) starts before the initial class is known. The [updated comparison with version 2, §§3.3–3.4](../../../../../simulator/predictive-states.md#a-point-of-contact-with-finite-mathematics) distinguishes storage for individual certificates, reusable rules and deterministic simulation. The original comparison below records what was available at the earlier checkpoint.

Yosef Akhtman's [*Paradoxes of Infinity as Reductio ad Absurdum*, v1, sections 5–6](https://www.preprints.org/frontend/manuscript/9b95ce3a78fabc054de32b654ac82b80/download_pub#page=8) motivates finite and periodic foundations and discusses the limits on a bounded observer. There is a concrete affinity with [our finite mathematics question](../../../../../foundations/finite_math/relative_infinity_research_notes.md). Both ask what remains available inside a specified frame. The distinction here is that we explicitly give the interventions, reachable histories and output whose predictions survive the reduction.

A finite rule for an observable is compatible with continuous underlying dynamics, as the example above shows. Establishing that all physical states are finite would require a further argument. Even the intermediate proof here uses ordinary real analysis. A finite table with some rational checks is only one part of a fully finitary foundation.

There is also a logical distinction. In v1 section 3 the author assigns a role to an infinite registry. The usual coding of finite formulas and proofs needs no physically stored table of every proof. The [standard incompleteness results](https://plato.stanford.edu/entries/goedel-incompleteness/) concern theories with specific expressive and effective properties. The [10 November 2026 revision, abstract](https://doi.org/10.20944/preprints202508.1744.v2) recasts the condition in terms of interpreting Robinson arithmetic and distinguishes the halting result. That is a substantive change. A finite model outside those hypotheses can have decidable truth without overturning the theorem. This comparison uses the supplied v1 and the v2 abstract. No assessment of a v2 formal proof is claimed.

The contact experiment also gives a way to challenge our reduction. Keep state A but allow a dark source, a displaced environment or a finite recycled supply. The same next read can then give a different answer. A three-state predictor of the original binary output cannot be substituted for the physical world in those experiments.
