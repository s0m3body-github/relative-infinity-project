# Can an organism afford to learn when its experience still applies?

[Derivation](math.md) · [Calculations and failures](runs.md) · [Assumptions](inventory.json) · [Previous experiment](../preservation/README.md)

A receiver can spend energy to find out whether yesterday's test says anything about today's transfer. Its only evidence comes back over a line that can itself be wrong. **The receiver can learn something real and still be better off without the lesson.** In this model, charging three energy units makes even perfect information about the environment too expensive to improve the task at any prior we allow.

## Which direction failed?

A reliable contact copies a sign. A bad one gives a fair sign. The hidden type either persists or resets between visits. A simple echo can give exactly the same observations forever if the forward and return faults trade places. A second independent return can break that ambiguity. So can a single remote bit that stores the first sign, compares it with the second and sends one answer back.

| Two visits, equal odds, reliable fraction 1/2 | Correctly identify which link persists |
|---|---:|
| Ordinary echo, including a duplicate | 1/2 |
| Different return path on each visit | 33/64 |
| Remote bit, return the product | 34/64 |
| Two return paths, retain two parities | 35/64 |
| Two return paths, retain all four signs | 283/512 |
| Send constants to test the return alone | 9/16 |

The last row exposes a shortcut in this first experiment. It uses the assumption that one path becomes reliable across time as the other loses persistence. We then held the return law fixed and asked only whether the outgoing process persists. With a fresh return type each time, the best memoryless circuit gets **33/64**. One remote bit reaches **34/64**. It reaches the same bound under every allowed common return persistence. [Sign histories](receiptpath.json) · [All two-visit programs](receiptcode.json)

## Who benefits from experience?

Let the two visits happen during one lifetime. The training station can die before returning its mark. The receiver can also die. A later assignment requires keeping a reference locally, sending it to a backup, copying it if equipped, or giving it up. The receiver can pay for a fresh early check, then decide whether to entrust its reference to the outgoing line. The training mark says something about **whether that check will still be relevant** when the actual transfer occurs. The original earns nothing for staying alive. Only the final diagnosis earns credit.

We tested 1,536 combinations of initial reserves, waiting time, contact quality, copying and later check accuracy. For each combination we varied the prior probability of persistence over the whole interval from zero to one.

| Cost to original | Settings where a real receipt can beat skipping | Settings where perfect regime knowledge can beat skipping |
|---|---:|---:|
| One unit, forward probes already supplied | 43 | 45 |
| Three units, probes paid for as well | 0 | 0 |

Each count requires a strict improvement for at least one prior. The remote station separately spends two units. In all 43 wins copying was unavailable and the reliable fraction was 1/2. For the one-unit wins the paid but erased controller could match the untrained task score at the selected peak. The charge still mattered for survival. The oracle knows whether the environment resets. It cannot see the next pulse or the individual channel draws. [Price bounds](receiptprice.json)

## Is a survival sacrifice inevitable?

Take the best untrained diagnosis. Among all strategies tied there, use the one most likely to keep the original alive. Then allow every mixture of training and skipping.

* **At the 43 selected peaks of diagnostic benefit**, no improvement survived this protection requirement.
* **Away from those peaks**, 29 settings admit a strict improvement in both diagnosis and survival on an open range of priors. For the other 14, the supporting-price calculation rules out an improvement at the protected survival floor across the entire range.

The difference comes from the comparison itself. Near a tie, the most protective untrained action can cease to maximize diagnosis. The next best strategy for the task can leave much less room for the original to survive. [Survival limits](receiptfront.json) · [Off-peak tests](receiptsides.json) · [Simpler controls](receiptmix.json)

### A controller that can do both

Start with two energy and four maintenance units. Wait one task round, with no copying and an unreliable pilot return. Let the forward environment persist with probability 217/288. On **one third** of starts pay to store the receipt.

* If the receiver paid, send the reference unless energy is five and the receipt is positive. In that case run the pilot. Keep on a mismatch, send on a match.
* Otherwise, keep the reference at energy six and send at four.

Half of all originals die during training. A further 1/16 of starts have a live original and no reply. All count. Compared with the most protective optimal skipper, the lottery increases original survival by about **1.56 percentage points**. Its gain in final diagnosis across all births is only **1.24 × 10⁻¹²** in probability, after the two rare qualification gates. An unrelated receipt with identical marginal probabilities reverses the diagnostic gain. A fair half instead of a third falls just short on survival.

The same one-third controller improves both outcomes throughout $3/4<w<963/1277$. At exactly 3/4 the survival comparison reverses. This is a narrow theoretical example of how the value of experience depends on the alternatives already available to the individual.

## What remains open

The model supplies the goal, priors, small action menu, clock, decision logic and lottery. One training sign selects a different physical action under a frozen rule. The controller has yet to discover the rule or learn the prior. Advance tapes reproduce all accepted contact statistics. No result here identifies native randomness, consciousness or subjective continuity.

The next test is to remove the supplied prior. Can one receiver learn which checks remain useful across several paid encounters, while deaths censor the very evidence it needs? An appropriate control must match the history of the survivors and count the individuals that never report.
