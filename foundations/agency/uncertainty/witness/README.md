# Can an observer detect a reused choice?

[Origin of uncertainty](../README.md) · [Proof and wiring](choices.md) · [Measurements on the repair memory](records.md) · [Weak disturbance](weak.md) · [Trial design](sampling.md) · [Evidence and replay](runs.md) · [Assumptions](inventory.json)

**In this circuit an observer can collect every repair record, then inspect any three of four returning bodies, and still miss a hidden correlation. The fourth body exposes it with four local comparisons.**

[What can a receiver do with that correlation?](../integrate/README.md) The follow-up distinguishes operations within each laboratory, messages between laboratories and the ability to keep quantum records across flights.

[Four moving bodies](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/README.md) meet 156 times. Each participant undergoes a disturbance and a coherent repair, giving 312 opportunities to choose a rotation sign. One source draws an independent fair sign each time. Another uses a smaller supply prepared before launch. The bodies move and interact identically in both models. The observer never sees the sign source.

## A test with eight readings

Give the second source **310** independent bits and the [specified wiring](access.json) (row `3-15`). Start the logical spins independently and completely mixed. Every measurement on all the repair memories and any three returned spins has the same distribution in both models. Now allow a fourth spin.

1. At each body read its final logical Z and the Y of the changing bit in its **last** repair register.
2. Multiply the two signs there. Deliver the four products for comparison.
3. Multiply all four. The 310-bit source gives **+1 with certainty**. Independent renewal gives **+1 half the time**. A negative result excludes that wiring in this ideal model. A positive result in one flight is inconclusive.

The last contacts occur at meetings 155 and 156. The last four signs each include bit 1 and subsets of six other bits specified by masks 53, 29, 23 and 63. Their XOR is zero. Each local product reads the negative of its rotation sign. Four minus signs cancel. The observer only needs calibrated local axes and a later comparison of the products for this test. Joint processing can test a second independent constraint.

## How much of the source does an observer expose?

Keep the entire coherent repair memory available. Require a *single* rival source to match every measurement when the observer can also collect up to $k$ returned logical spins. In this fixed circuit the exact minimum independent fair-bit supply is

| Additional bodies available | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Minimum bits prepared before the flight | 304 | 306 | 308 | 310 | 312 |

The [lower bound](choices.md) counts how large a quantum state each fixed sign history can populate. The constructions attain it. Removing one independent bit from each design exposes a test with trace distance $1/2$ at the corresponding boundary. The [full search](access.json) covers all 16 subsets for each design. Supplying the whole sequence of 312 independent signs in advance remains equivalent to drawing them during the flight.

The distinction matters for Martin Hajduch's question about a generator inside the universe. A receiver can exclude a restricted source with too little variation. **The time at which a choice became fixed remains undetermined when all available joint states agree.** The bound assumes the same quantum law, mixed inputs and coherent records. It excludes other hidden variations or escaping copies. It gives no universal random-bit cost, evidence of intrinsic indeterminacy or inference about subjective experience.

## What makes the records informative?

* [A repair can expose a phase](records.md). The same corrected spin and classical error addresses can conceal different quantum memories. With known rotation signs a receiver collects ten selected bits and recovers two distinct Bell pairs, one with the original reference and one with the returning body. The launch X sign and actual returned X sign are independently fair. Both can be read in one run.
* [A long history can fit in a small receiver](weak.md). With calibrated coherent faults, eight working qubits can retain all correlations of 312 addresses in emission order. Randomizing their phases can fill the whole memory space. The calibration assumptions are decisive.
* [A check can cost more than the predictor](sampling.md). With a trusted private test on one eighth of rounds, 176,176 rounds with no detected failure suffice at 5% risk for the earlier 1% seven-sign agreement criterion. Advance knowledge of the checks defeats this inference.

These are mathematical and numerical results in a supplied model. The [parallel study of returning carriers](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/bath/README.md) removes fresh repair registers and lets the disturbance return. A useful next test would replace the supplied sign wiring by matter on those paths and require the four local comparisons to survive finite phase and delivery errors. Count every added carrier, preparation and channel.
