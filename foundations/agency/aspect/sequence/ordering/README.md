# Can a controller discover when its actions matter?

A simulated controller learned which of 32 return times could change its own later reports. It succeeded **99.24%** of the time on a final reversal. Silently shuffle its learned flags and success falls to **10.27%**, even though the controller makes exactly the same number of requests. The useful memory was a relationship between the flags and the wiring.

[Learning and matched devices](window.md) · [Blind test](probe.md) · [Fault calibration](degree.md) · [Reproduce the results](replay.md)

## A controller that tests itself

The device repeatedly reports a binary state with independent errors. Its controller can request a change to the sign returning to it. Only a quarter of requests get through. A lasting reversal requires at least one discrepancy at a permitted time and none at a forbidden time. The 17 permitted times are unknown.

The controller tests one position per epoch and compares the majority of 25 reports before and after the return period. It receives no delivery receipts. After 32 tests of each position it uses all positions with at least two observed reversals. The body keeps every real state change across training. Every initial preparation counts.

![Reversal after learning, under three disturbances, and with longer training](ordering.svg)

Two surprises follow. First, if the permitted positions change every epoch, performance is only **1.79%** under the same learner. Second, even with stable wiring, permanent flags eventually accumulate false positives. At either fixed confirmation threshold, training forever would reduce success to about **1.33%**. The [calculation](window.md) also gives a way around this failure with growing count storage.

## Three questions that need different tests

1. **Can a controller steer the device?** Two devices give the same distribution of every public report under every blind request count with private, uniformly chosen positions and fair signs. A writer that knows the stable schedule can reach **99.25%**. When the schedule is secretly renewed each trial the best writer without receipts reaches **29.55%**. Retaining one bit about request timing helps distinguish the devices. [Proof](window.md)
2. **Can a tester rule out a fixed disposition?** If some writer can reverse at least 99% of the time through the specified port, a tester can flag a departure from the fixed reference with at least **95.05%** probability in **29** independent trials. Request a fair sign at 14 random positions per trial. False alarms under the reference are about **0.013%**. Other responsive devices can trigger the flag too. [Certificate and failure with a leaked mode bit](probe.md)
3. **Can a tester just watch?** A wire can match a full binomial fault histogram and all pair statistics while making a controllable device look exactly fixed. In this example, calibrating triples plus the probability of exactly three faults, or all four-slot distributions alone, rules out that concealment at the 99% target. [Constructions and bounds](degree.md)

These are probability calculations for classical devices. We supplied the exploration rule, reversal objective and gates. There is no fitted human parameter, biological measurement or claim that this ability requires experience. The [sealed-tape equivalence](../../../uncertainty/sealed.md) applies when the same conditional laws are implemented with inaccessible predetermined inputs. The [human reporting study](../README.md) asks a different question.

The next discriminating test is to change only **some** of the wiring during a life. Can the controller recognize that a once useful mark has become misleading and spend scarce attempts to check it again? A control should have identical opportunities but no record of where its previous interventions worked.
