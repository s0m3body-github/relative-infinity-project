# Reproduce the finite memory experiments

[Overview](README.md) · [Assumptions](inventory.json) · [Previous timing experiment](../port/README.md)

From the repository root, using Python 3.10 or later with the standard library, run the following. The replay needs no downloads. Pass one or more table names after `verify` to restrict the expensive calculations. The name `previous` replays the four original phases at 882 probes.

~~~sh
module=foundations.agency.aspect.sequence
python3 -m unittest "$module".finite.test_{cap,life,cut,noise,blind} "$module".port.test_{wire,calendar,limit,reverse,challenge}
python3 -m "$module.finite.verify"
~~~

The test line uses Bash brace expansion. The complete check covers 40 tests, 214 comparisons and 642 backward checks. All main calculations propagate probabilities rather than sampling outcomes.

| Question fixed before the corresponding run | Source | Evidence |
|---|---|---|
| [Clip the counter](cap-plan.md) | [cap.py](cap.py), [back.py](back.py) | [75 comparisons](cap.json) |
| [Read a message after disconnection](life-plan.md) | [life.py](life.py) | [50 comparisons](life.json) |
| [Limit the memory across a return](cut-plan.md) | [cut.py](cut.py) | [42 comparisons](cut.json) |
| [Inject ordinary wire noise](noise-plan.md) | [noise.py](noise.py) | [18 comparisons](noise.json) |
| [Challenge the independence assumption](blind-plan.md) | [blind.py](blind.py) | [25 comparisons](blind.json) |
| [Original reversal](../port/reverse-plan.md) | [forward](../port/reverse.py), [backward](../port/backward.py) | [four phases of 12-9](../port/reverse.json) |

These are successive model investigations. The later questions were chosen after seeing earlier outcomes. The probabilities are specified examples. The [human data study](../README.md) did not supply the calibration.

## Numerical controls

**Counter.** Each phase record in `cap.json` reports agreement probabilities and expected intervention costs in units of $10^{-12}$. `agree0`, `agree864` and `agree8640` count intervening ordinary reports after the attempted writes. `changed` counts returns different from emissions, including cases with no count motion. `steps` counts actual balance changes during those same slots. The disconnected case supplies the private balance motion and agreement used by the reader. The command gates on the external wire can still switch when a private device ignores them.

Each transition first floors the probability of stepping up and then splits an integer mass, preserving the total. At precision $B$ this costs at most $2/2^B$ in total variation per occupied cell. There are at most $2K+1$ counts and at most ten vote totals during majority counting. Accumulate this error across steps and multiply by the bridge length for cumulative unit costs, including a further rounding allowance on the direct reward. Compare 80 and 112 bits. At 112 bits this propagation error is below half a reporting unit, so allowing one unit also covers rounding. The aggregate table uses ordinary decimal display precision.

[Backward evaluation](back.py) separately propagates the final nine-vote majority and two integrated costs through all 210 phase schedules with no extra delay. It uses exact rates, exact terminal probabilities and a 96-bit grid with at most two units of flooring loss per backward step. The previous four phases add 12 more checks. The first implementation read the empty destination table, raising a key error before returning the finite scores. The corrected version reads the previous slice. A regression changes an archived cost by four units and requires rejection. No input changed.

**Lifetime.** For $K$ use $2K+1$ votes. `short` uses $\lfloor(3/2)^K\rfloor$ slots. The main write uses $3^K$. `now`, `adverse` and `expired` start at the wrong stop and delay by 0, $4^K$ and $14^K$. `aligned` changes the starting stop. `common` averages the two starts, equivalent by symmetry to a fixed old sign and a fresh fair request. `kept` tests the old sign with ordinary writes throughout. For each matrix product round every entry down. Compute lower probabilities of each majority separately, then subtract the complementary lower bound from one. The resulting intervals use units of $10^{-14}$ and must intersect at 192 and 224 bits. Check the first-step equations by rational arithmetic. The mean is displayed as a float.

**Symbol and noise.** Use fractions for all decisions. The memory search checks 4, 144 and 2,304 restoring tables for two, three and four symbols. For each table propagate every sign or bypass word through length six. A probability of positive type is carried by an affine map. Maximum and minimum therefore propagate by the endpoints alone, verified against enumeration before continuing to 32 slots. Full word enumeration checks the two-signal noise bound for all 27 deterministic feedback rules and 16 events per noise level. The subset example compares a binomial convolution against drawing faults without replacement. Decimal table fields are summaries. [Portable replay](verify.py) also regenerates the [figure](figure.py).

**Scope.** The observer sees emitted signs at its specified port. The calculations assume an honest display. A [calibrated replacement](../port/checks.md) can move a record downstream if the reader lacks a protected tap. The present controls neither establish where a human memory resides nor distinguish freshly drawn from predetermined inputs.
