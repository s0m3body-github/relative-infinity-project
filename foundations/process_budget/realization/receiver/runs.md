# Physical receiver evidence

[Result](README.md) · [Initial design](protocol.md) · [Second design](extension.md) · [Return contract](return-protocol.md) · [Held-out phases](transfer.md) · [Conditional calculation](between-protocol.md) · [Earlier inputs and provenance](../runs.md)

26 December 2026. Project calculations with AI assistance. The two-source lower bounds and recovery argument await independent scrutiny. No laboratory data were generated. The input field, witness arithmetic and hardware simulation have different error budgets.

## What was fixed when

The initial design was recorded at working revision `5652b07c`. The earlier three- and five-phase targets and fits were already known. Field propagation and the four frozen forecasts ran independently. The [first scores](scores.json) keep all four failures. The 17-phase fits used the enlarged grid. They are retrospective. At `cd20ff0b` the six fitted receivers and transfer contract were fixed before starting the sixteen new midpoint propagations. The second forecasts and midpoint tables were both retained at `1eb648d4` before scoring. The phase interpolation exercise followed the scores. These are working revision identifiers. The public checkout includes the protocols, sources, witnesses and checks together.

| Study | Working pin | Jobs including reduction | Evidence | What to check |
|---|---|---:|---|---|
| pointer-field | `148874a0` | 58 | [targets](targets.json) | Twelve new phases, refinement to 120, travelling wave and earlier certificates |
| pointer-motion | `724fd003` | 75 | [motion](motion.json) | Four frozen receivers, 17 inputs each, clocks, inverse and adverse contacts |
| pointer-score | `5df1257f` | 8 | [scores](scores.json) | All four transfers miss, both five-phase cases miss the same three |
| pointer-limit | `3c5716f4` | 8 | [fits](fits.json) | Integer collective effects, prices and count kernels on the 17 fitted rows |
| pointer-mid | `82468792` | 34 | [midpoints](midpoints.json) | Both grids for all sixteen withheld inputs |
| pointer-return | `fc4b0fdf` | 22 | [returns](returns.json) | Six unchanged forecasts, return maps and stronger exclusion margins |
| pointer-check | `ce1febf8` | 10 | [comparison](check.json) | Signed differences, compatible groups, failing kernels and independent forward evaluation |
| pointer-between | `967a7461` | 16 | [envelopes](between.json) | Knot uncertainty and fourth derivative premises, including the loose adverse control |
| architecture-review | `ce1febf8` | 11 | [regression extract](regression.json) | Existing measurements, controls and versioned studies |

All 242 jobs finished on attempt one across Brain (51), D1 (90) and D2 (101). The reductions include overlapping tests. Job completion measures execution, and the adverse scientific verdicts remain in the evidence. Each file includes its source digests. The field table for the five earlier inputs at grids 60 and 90 comes from [the prior calculation](../propagation.json).

## Numerical controls

* The fourth-order field control gives relative error $1.58\times10^{-8}$ or less at time 40 on the moving wave. Maximum reported charge drift is below $3.89\times10^{-11}$. The 60 to 90 change on the withheld mean readings is below $3.27\times10^{-7}$. These diagnostics cannot bound all continuum errors.
* Direct exponential action checks the scalar path and a noncommuting two-level example. The main hardware solver uses the exact path reduction, including finite clock tails. There is no independent exponential calculation on its entire many-body space. See the [clock and gate controls](motion.py).
* [Independent forward evaluation](verify.py) reconstructs the six position laws in complex ball arithmetic. The largest disagreement with simulated readings is below $1.12\times10^{-14}$. Both lower-bound calculations use the same signed prices. The [second proof](price.py) changes the formation of the source vectors, the matrix positivity check and the discarded-tail estimate. Its strict margins apply to the stated numerical inputs.
* The architecture review ran 1,068 simulator tests and 119 study tests. Of 33 registered experiments, three were fresh calculations and thirty were archive checks. Six retained flagged controls. No replacement earned assumption-removal credit. Both fresh measurement replays preserve 132 joint passes, 83 joint gaps, 33 reference-only and 13 candidate-only cases. The stage-survival report matches all 261 historical case digests. Ideal matches 258. The existing `stanford-ring-bragg-narrow`, `three-cloud-gravity-phase` and `tungsten-source-phase` differences remain visible. These measurement runs supply regression coverage only.

## Reproduction from the project root

Use the [numerical environment](../../../../rip_queue/requirements.lock). On the project nodes use the named [studies](../../../../rip_queue/studies/) with their paired recipes. The following portable checks use the archived field rows and fixed witnesses. The fit module checks the matrices without solving the optimization again. The unit tests include a separate five-phase search.

```sh
python3 -m foundations.process_budget.realization.receiver.fit
python3 -m foundations.process_budget.realization.receiver.score
python3 -m unittest discover -s foundations/process_budget/realization/receiver -t . -p 'test_*.py'
```

```python
from foundations.process_budget.realization.receiver import between, price, score, verify
for key in verify.CHIPS:
    row = verify.evaluate(key)
    print(key, row["n"], row["worst_new"], row["miss"])
    if key.startswith("joint-"):
        print(price.check(score.read("fits.json")["results"][key]))
print(verify.evaluate("labels"))
print(between.review({part: between.evaluate(part) for part in between.PARTS}))
```

For fresh trajectories use [the first field driver](targets.py), [the midpoint driver](reserve.py), [the four original receivers](motion.py) and [the six replacements](return_study.py). Each exposes `PARTS`, `evaluate(part)` and `review(rows)`. For example `reserve.evaluate("90-209")` runs the first withheld midpoint on the finer comparison grid. Run every listed part once and supply a dictionary keyed by part to its own review. To re-score new outputs, keep the same keys and consume the new field and motion tables in a separate reproduction tree. The issued checks deliberately read the archived JSON. The search can return a different witness on another platform. Compare the inequalities and signed errors before drawing conclusions.
