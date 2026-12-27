# Does the uncertainty come from the source or from the detector?

[Origin of uncertainty](../README.md) · [Earlier hidden routes](../routes/README.md) · [Research record and reproduction](runs.md) · [Assumptions](inventory.json)

Two objects can give the same reading every time we leave them connected. Which one was carrying a memory between visits? Martin Hajduch's question about an embedded random generator suggests a simple intervention. Give the observer a way to exchange the connections. Then ask how much it must bring to the experiment itself.

**A detector can pass a test without ever listening to the source if it knows what will be asked.** In the strongest control we allow the detector to have arbitrary memory, coordinate all its answers and learn earlier choices. The investigator retains seven private bits. A fully deterministic tape, prepared independently of the detector, works just as well as seven fresh random choices.

## Start with five sites

Record a ring of five bits with two adjacent ones. Time passes. A detector that retained this pattern can replay it at any rotation. Redirect each incoming slot $i$ to $2i$ modulo five. An incoming pattern now shows two separated ones, whatever the slip. Someone who saw only the new pattern could miss the distinction. The observer needs its first record.

But if the detector knows the new wiring it can prepare the separated pattern itself. The final experiment picks among several possible exchanges **after** acquiring the first record. The retained pattern determines which choices would still be distinguishable if the clock slips or a bit is damaged. The private register selects the actual one.

## Results in the stated models

| Experimental question | Finding |
|---|---|
| [Where does persistence reside?](cross.md) | At the same 64% single-use rate, swapping two receivers identifies the side carrying persistence within 1% error in 117 independent four-reading blocks. Reusing the same two units on each side has an error floor of 29.84%. |
| [Which wiring is best?](cycles.md) | For independent copies with a known common law of the two records, joining separate loops strictly improves the optimal binary decision whenever the records are dependent. At 64%, 17 units per side on a single loop need 136 individual readings. |
| [What if the whole apparatus drifts?](drift.md) | A cyclic translation becomes completely invisible. With a different wiring only 40 of 524,288 possible 19-site first patterns remain ambiguous when comparing two specified routes. |
| [Can an independent replay be detected?](challenge.md) | With 19 sites and seven private bits a detached detector passes with probability at most 1/128. For the stipulated source ensemble the miss rate is 0.2691% after two clean blocks or 0.0670% after three blocks allowing one damaged bit per return. |

The last comparison uses a trusted controller with access to the first record and a protected private register. It assumes the detector cannot learn the current setting before committing a reply. The honest source supplies a slipped copy of each independent, uniform first word. The detector alternative can supply any first word. Losses, leaked settings and feedback have to be accounted for. A hidden common cause correlated with the settings or an ordinary side signal can defeat the inference.

These are analytical and computational results about accessible records. The physical exchanges are simulated. No live detector has been tested. Nothing here determines whether the initial private information existed before the universe began to evolve, or whether any physical choice is experienced.

## What would push this further?

The [moving observer study](../courier/README.md) tests the other half of the design, the private setting itself. An observer can learn a choice from a body that reveals nothing in any single inspection. An isolated reference limits how often a surviving record can agree with the choices that actually arrive. A temporary record can have existed even after perfect restoration.

In the [parallel study of moving records](../../../../quantum/energy_exchange/assembly/memory/transfer/dependence-plan.md) a joint record can evade individual detectors. Replace the trusted classical first word with a locally acquired record spread across several carriers. Count the necessary contacts, the record disturbance and any return path from the controller. Test the same choices with the control register carried by a finite device subject to the same losses as the source. It is still an open question how a physical observer can constrain the independence of that register using only its own records.
