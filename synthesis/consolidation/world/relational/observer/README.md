# Can an observer predict what its own memory will do?

**Relative Infinity™ · 25 December 2026 · Universal physics simulator**

**[The Vanishing Signal](../../../../../repo/publication/vanishing-signal/README.md)** · [Illustrated article in PDF](../../../../../repo/publication/vanishing-signal/The-Vanishing-Signal.pdf) · [Try the offline experiment](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.31/Keep-the-Signal.html) · [Reproduce the figures and target decisions](../../../../../repo/publication/vanishing-signal/record.md)

**[How Much Calibration Information Can Waiting Replace?](calibration/README.md)** The working manuscript covers the cost of obtaining a distributed record, the memory required after calibration and the precision required to make the bank. [Paper](calibration/waiting.pdf) · [When Waiting Hides a Distinction](calibration/snapshot.md) · [Review packet](calibration/review-packet.zip) · [Review questions](calibration/review.md)

**[Can an observer remember a signal after it disappears?](snapshot-physical.md)** Three histories produce the same late velocities. Recording early lets a courier move different targets. Exporting the records before pickup removes the distinction for that reader. [Controls, comparator change and evidence](snapshot-runs.md)

**[Can a better reader use the same record earlier?](regeneration.md)** Two fresh contacts recover an interrupted decision. Selecting the program once uses the same imperfect word directly. A compact analog counter and a digital contact network pay different costs. [Evidence, adverse cases and study IDs](regeneration-runs.md)

**[When does one observer have the answer?](collection.md)** Eight separated stations suffice for a fixed question. Nine mode pairs on one moving body collect all 353 identities. An [interruption test](collection-program.md) finds a delay between the ability to export the correct bits and the ability to use the acquired modes for every later stop. [Time bounds](collection-math.md) · [Evidence](collection-runs.md)

**[How long must an observer measure before it can predict?](cost.md)** With one calibration message and a constant unknown gain, predictive state grows cubically in the stopping horizon. A physical chain chooses its own comparisons. A parallel bank can distinguish 353 preparations while the closest contacts are still in progress. [State proof](cost-math.md) · [Time and information](cost-time.md) · [Evidence](cost-runs.md)

**[What changes when prediction begins before writing?](writer.md)** One binary decision can require 18 states, arbitrarily many states or a calibration record missing from the input. The first ambiguity at ±1% occurs at 36 writes. For all stops through 108 we test physical acquisition, a [minimal table](../../../../../simulator/predictive-states.md) and [1,635 terminal replays](writer-runs.md).

**[How long does a reader remain reliable?](lifetime.md)** A second read can give a false positive, and a fresh reader can give the same wrong answer if a disturbance moved the record. A relay reuses the initial excitation for twelve launches at nominal zero. [Three states predict arbitrary read and clear strings](finite-reader.md) under a specified supply and intervention model. [Evidence and limitations](lifetime-runs.md)

**[Can an observer forget while its history still moves another body?](isolation.md)** A blank that cannot return displaces a stationary reference. A second apparatus uses the displacement to move a target. Its binary decision survives errors large enough to prevent recovery of the full label. [Protocols and evidence](isolation-runs.md)

[Observer architecture](../../../../../simulator/observation.md) · [Mechanics and work](mechanics.md) · [Microwave limit](microwave.md) · [Assumptions](inventory.json) · [Evidence and reproduction](runs.md)

**Follow-up · [What leaves with a reset memory?](phase.md)** The single-channel result below concerns C. Keeping S alone resolves all nine nominal labels. A coherent reference distinguishes eighteen after reset. The equal-action control shows why these labels require calibrated writers. [Evidence and original failures](phase-runs.md)

**An observer can have enough information for one prediction and too little for the next.** In this model, two different exposures give the same reading on a detector with one physical contact. Both predict the same immediate action. After three more identical writes, one body leaves a later target practically at rest and the other sends it away at speed 1.33333. Adding the missing contact makes the predictions distinguishable before those writes.

This is a numerical and mathematical result for a proposed classical apparatus. Each action follows from the evolving physical state. A separate analyst asks what could have been predicted from an earlier reading. Neither the inference nor the correct answer drives the apparatus.

## Three operations on one history

| Operation | Implementation here | Information boundary |
|---|---|---|
| Obj | [Local Hamiltonian interactions](../../../../../simulator/observer_register.py) evolve the storage body, carriers, readers, targets and blank | Initial positions and modes, fixed contacts and physical forces. No scheduled callbacks or event list |
| Obs | [Project a reader and select its population differences](../../../../../simulator/observation.py) | The verification readout sees the selected receiver's local modes. The physical transfer to those modes occurs inside Obj |
| Infer | Enumerate all nominal counts compatible with the record and error box | External calculation using a declared family. A missing channel, multiple candidates or an empty set is meaningful |

A physical observer is the prepared apparatus. Its observation is the accessible result of an encounter. The simulated target responds to its local interaction regardless of what the analyst concludes.

### Test the boundary both ways

The [access experiment](access-protocol.md) changed the initial complex amplitudes of all eight writers while preserving their coupling to the storage body. After writing, the outgoing carriers had different states, lay outside the unit interaction radius and were moving away. The complete storage body and the future incoming systems agreed. At five later or quiet cuts all compared coordinates agreed bit for bit in **18 matched pairs** covering nine counts and two step sizes. Suppressing all intermediate inspections also left the final world identical in every case. The [archived comparison](observer-access.json) includes a separate fourth-order integration, with a maximum change of $1.73\times10^{-7}$ in populations or target speeds.

After physically transferring different prior records into departing blanks, the rearmed body and later assembly agreed to $1.28\times10^{-15}$. Disconnect both first-reader contacts and its balanced modes give no count compatible with the nominal calibration. Merely masking a readout in the analyst's copy never disconnects the apparatus.

The doubly disconnected reader also exposes a numerical trap. Its balanced population puts the downstream barrier **exactly** at the relative kinetic energy. In the ideal continuous system the relative motion approaches the barrier top asymptotically. The recorded finite-step trajectories turn back. Their apparent target speeds near 4/3 cannot certify a physical decision at this threshold. The disconnected test scores only the absent signal and incompatible inference.

Now keep only the first contact on the first reader and omit the blank. Use eight equal-energy carriers per train, with either a writing or a bypass polarization. Let $n$ and $k$ count the active carriers in each train. The history below uses $k=3$.

| First writes | Accessible first reading | Candidates at ±0.01 | Other reading if physically connected | Second target speed |
|---:|---:|---|---:|---:|
| 2 | 0.18084342 | 2 or 7 | +0.85796150 | 0.00000020 |
| 7 | 0.18084342 | 2 or 7 | −0.85796150 | 1.33333316 |

The two first readings agree within $4.5\times10^{-15}$. The complete storage states differ. Their later actions are therefore consistent with the access invariant.

## Exactly when one extra bit matters

For unit writing action the storage angle is $\theta=2\pi n/9$ in the population and coherence plane. The ideal first and second readings are $\sin(\pi\cos\theta/3)$ and $\sin(\pi\sin\theta/3)$. The first has five classes, with four ambiguous pairs $n,-n$ modulo nine. The second separates every such pair by sign. At error 0.01 the boxes for distinct first classes are disjoint.

For a fixed future preparation $k$, associate each possible earlier history with an error box $B_n$ and a scalar future prediction $v_n$. With arbitrary bounded errors and an unrestricted external predictor, the optimal worst-case absolute error is

$$
e^*(k)=\tfrac12\max_{B_n\cap B_m\ne\varnothing}|v_n-v_m|.
$$

Any reading in an intersection forces at least half the gap. Conversely, for each record take the midpoint of the extreme compatible predictions. This proves equality without estimating a probability distribution. In particular, two chains of overlapping boxes need not share one common reading.

The target receives speed $4/3$ for $n+k$ in $A=\{-2,-1,0,1,2\}$ modulo nine, zero otherwise. The conflicting pairs are counted by half the size of the symmetric difference of $A-k$ and $A+k$. This gives the circular distance from $2k$ to zero.

| Future active writes $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Predicted conflicting pairs with one contact | 0 | 2 | 4 | 3 | 1 | 1 | 3 | 4 | 2 |
| Simulated at both resolutions | 0 | 2 | 4 | 3 | 1 | 1 | 3 | 4 | 2 |
| Conflicting pairs with both contacts | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The [prospective comparison](prediction-protocol.md) followed the two and seven example. All [81 preparations](observer-prediction.json) ran with both physical readers and both resolutions. Changing later inputs left earlier readings unchanged. The largest refinement change was $7.15\times10^{-8}$ or less. Energy and momentum errors were below $5.28\times10^{-7}$ relative and $2.14\times10^{-14}$ absolute.

At speed tolerance 0.01, one channel suffices for $k=0$. Each nonzero $k$ gives worst-case error near $2/3$, so at least one additional binary distinction is necessary. A bit giving the sign of the second reading on the ambiguous pairs suffices. That claim conditions on the known future preparation and nominal count range. The physical apparatus acquires a continuous mode. The code-length result assigns no energy price to that bit.

## How a record moves matter

The [autonomous counter](register-protocol.md) uses two degenerate complex modes with fixed total action. A writer rotates the pair by $\pi/9$ on a full traversal. Two reader mode pairs acquire population contrasts. The first pair affects a repulsive potential encountered by the moving reader and a target. Relative kinetic energy is $1/3$. The peak potential is $2/3$ times the second-mode population in that pair. Above threshold the bodies reverse their relative velocity and the unit-mass target leaves at speed $4/3$. Below threshold the reader passes. No condition in the integrator branches on count or desired action.

* In the [matched experiment](observer-decision.json) with zero versus four writes, both storage bodies at time 49 were at rest at the origin. Their mode energies differed by $9.33\times10^{-15}$. The nearest other body was six units away. Initial assembly energy and momentum were 32.5 and 21 in both. The target speeds were 1.33333329 and 0.00000020.
* Fifty standard two-round cases passed the bounded-error readout and action criteria. The [prepared controls](readout-protocol.md) include randomized arrival times, ±1% **action** errors and a 1024-unit wait. Stability uses exact degeneracy and isolation. A ninth write aliases zero in the population readout. A 12% gain error makes eight appear as zero. A reader without mode excitation has no certified answer.
* The reset transfers the old complex state to a fresh, phase-aligned blank. The blank brings mode energy 1 and kinetic energy 0.5. Each reader brings mode energy 2 and kinetic energy 1. The write and bypass carriers each bring 1.5 at unit action. A second reader, train and target are present from initialization. The outgoing blank retained the prior state to within $4.11\times10^{-15}$. Without the blank, four followed by three read as seven. A 0.3 radian blank phase error left a reset discrepancy of 0.293. The experiment demonstrates reuse by export. It does not regenerate the spent blank.

## Can the radiating body itself remember?

The [spring and excitation readers](mechanics.md) distinguish different features of the same illumination. The [wave experiment](wave-protocol.md) asks a different question. Can a freely recoiling relativistic receiver store a binary record in a degenerate pair and use that record to scatter a later wave?

The two histories exchange the occupied write port. At incoming coordinate 256 the stored $C/N$ values were −0.999984 and +0.999984. The principal trajectories gave identical position, proper time, energy and momentum at that cut. The outgoing waves can differ far away. The next probe is identical.

| Condition | Returned probe energy, + history | Returned probe energy, − history |
|---|---:|---:|
| Nominal | 90.9570% | 0.3040% |
| Wait 1024 more units | 90.9570% | 0.3040% |
| Remove register-to-read coupling | 0.9556% | 0.9556% |
| Increase write coupling to 64 | 0.9945% | 0.9149% |

In the [wave histories](observer-wave.json) the read pulse supplies energy and changes both recoil and conjugate coherence. After a repeat write on the same line both returns fall below 0.9%. Stronger writing coupling degrades this particular excitation-based memory. The [verification ledger](runs.md) keeps the failed test, its repair, a strict numerical replay discrepancy and a separate proper-time implementation.

The nine-state register uses nonrelativistic particles with selected interaction lanes. The radiating receiver uses a postulated relativistic three-port interaction and demonstrates a binary decision. The two mechanisms have separate assumptions. A common wave apparatus performing nine-state counting, physical inference and repeated reset remains open. The simulator still supplies clocks, preparations and interaction laws. No Level 5 removal or new experimental result is claimed.
