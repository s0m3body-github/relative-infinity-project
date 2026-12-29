# Can an observer learn which signal it used?

[Agency](../../README.md) · [Previous two-reader test](../twins/README.md) · [Proofs](memory.md) · [Memory devices](devices.md) · [Physical records](paths.md) · [Reproduction](runs.md)

**A controller can learn to compensate for a disturbance and still have no way to tell how often its actions agree with the original input.** We built a counterexample and specified an additional measurement that separates the alternatives.

A local bit decides which of two operations happens first. The apparatus always performs both. A hidden disturbance can reverse their order. A remote report arrives later and gives a noisy hint about the disturbance. A controller retaining just one bit uses those hints to correct a future visit. Its success at the completed job stays constant throughout.

## What changes when the observer remembers?

At 85% reliable hints and a static disturbance the best one-bit program approaches 90.115% agreement with the hidden sign. We derived the exact optimum for every deadline. Every second extra hint leaves that optimum unchanged. With a changing disturbance there is a threshold below which remembering every earlier report cannot improve the action. At the first deadline where full recall does help, **one bit captures exactly half the possible gain**. Even where the best action stays the same, memory can sharpen the probabilities assigned to the alternatives. [Proof and stress tests](memory.md)

## Which state has to persist?

A qubit storing a rotating direction beat every one-bit program in the static 16-probe case. A three-state classical rule with an external block signal did better still. A classical pointer with a specified stochastic readout reproduced the complete tested qubit records. Frequent reading interfered with accumulation, and the ordering of the candidate devices changed when the disturbance drifted. [Resources and failed prediction](devices.md)

## What can still be hidden?

A later physical instruction can flip the source sign and also reverse the gate. The effects cancel in every permitted ordinary record, including the previous independent wire interventions. In one comparison the corrected first visit agreed with the emitted bit **40%, 58% or 100%** of the time. The difference depends on how that later instruction uses earlier outcomes. A protected copy of the last emitted classical bit distinguishes the mechanisms after commitment. A copy of the first bit alone fails. [Exact construction and audit](paths.md)

## What does this tell us about Hajduch’s thesis?

The calculations separate three properties. An input may be capable of changing an action. An action may retain information about a particular input. That input may have been open given the complete earlier physical state. Each statement requires its own test or physical premise.

These models preserve identical completed work, as required for investigating the [proposal that experience need confer no performance advantage](../../aspect/README.md). Their clocks, visibility, probability laws, allowed messages and state updates are explicit assumptions. The supplied criterion rewards agreement with the hidden sign. There are no measured brain-to-processor comparisons, calibrated reports of experience, or conclusions about the existence of subjective states.

A next experiment would price the auditor itself. Can a finite observer detect the compensating fault when writing its protected copy can disturb the next input? Compare a live return, an isolated duplicate, a preloaded program and an auditor whose recording operation introduces the very dependence it measures.
