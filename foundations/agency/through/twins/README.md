# Did the uncertain input actually affect the computation?

[Feedback programme](../README.md) · [Circuit and proof](records.md) · [Information bounds](information.md) · [Two readers](readers.md) · [Finite experiment](design.md) · [Reproduction](runs.md)

**A computation can depend on every incoming bit while its actions reveal zero information about the individual bits.** A second circuit can ignore both bits and produce exactly the same observations. We found a way to distinguish the two circuits in the model by intervening on the wires.

Two separated devices each complete the same two operations. The incoming bit selects which operation comes first. The final answer is always correct. The pair of first visits has a measurable correlation that depends on the settings. We compared three mechanisms with the same distribution of visits at every setting.

| Mechanism | If we invert one incoming bit, does its visit change? | Bits that visit reveals about its own input | What the two visits retain together |
|---|---|---:|---|
| Forward both inputs | Always | 1 | Both bits |
| Apply the same fresh fair flip to both | Always | 0 | Precisely their parity |
| Substitute a new independent pair | Never | 0 | Nothing about the old pair |

Here the disturbances are held fixed for the intervention and hidden for the information calculation. The second row still carries about 0.601 bits about the original pair when the settings are known. Measuring each part separately would miss it. Counting successful computations would miss all three differences.

### Making the distinction observable

Flip each traveling bit according to its own independent fair control. Protect the two control records until both visits are fixed. Undo those flips when scoring the joint visits. The first two circuits retain the maximum quantum Bell score. The substitute scores zero. **Let the substitute see both control records early and it passes too.** The experiment has to test isolation and timing alongside behavior.

[The proof](records.md) quantifies the fraction of preparations and settings in which both wires matter. [The sample calculation](design.md) gives the cost of testing that fraction with loss and imperfect isolation. The separate [information calculation](information.md) gives a sharp average bound for a restricted binary channel, and identifies the assumption that fails for a common disturbance. A [repeatable quantum reader](readers.md) supplies a second caution. It can always repeat the last answer while rewriting the device so its response to a different question changes completely.

### What follows for Hajduch’s thesis?

* **Established in the model.** Sensitivity to an input, information about it in the return and uncertainty given the earlier state are different quantities. Keeping intelligence or task performance fixed leaves all three open to investigation.
* **Assumed.** Calling any alternatives genuinely open requires a law specifying what the complete prior contains. A preloaded mechanism allowed a hidden setting message can reproduce the ordinary records. The apparatus and mathematical controls make different restrictions on those messages explicit.
* **Open.** Whether organized participation of open alternatives accompanies subjective experience. No measure of consciousness, ranking of brains and chips or discrimination of sedation was obtained. The [two measured spin campaigns](design.md) constrain a source under their own protocol. Neither measured these return paths.

The next useful test would hide the interventions inside an evolving controller. Can it distinguish its own causal influence from a correlated disturbance when all it retains is one physical memory, the disturbances persist across trials and the final task is unaffected? First try to defeat that test with a controller using preloaded instructions and exactly the same accessible signals.
