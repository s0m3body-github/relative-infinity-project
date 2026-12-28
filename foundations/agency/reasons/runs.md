# Tests of learned control and the cost of diagnosis

[Study](README.md) · [Derivation](math.md) · [Assumptions](inventory.json) · [Earlier experiment](../deliberation/runs.md)

## Order and scope

28 December 2026 UTC. Martin Hajduch supplied a note and checker identifying OpenAI ChatGPT as the contributor. These were post hoc calculations on the [previous checkpoint](https://github.com/s0m3body-github/relative-infinity-project/commit/6e885baf4e41c2164f9cf85edf54c6b20cf884dd). A separate replay of the supplied checker on D2 completed, including 65,577 provisional and zero completed differences, 160 pricing settings and 1,736 of 16,777,216 program triples beyond the classical score. The earlier private-input bound survived. We treat that as a replay of a contribution, with independent human review outstanding. The new implementation has separate record counting, policy search and scoring.

We recorded [the first design](https://github.com/s0m3body-github/relative-infinity-project/commit/df9ba68070e076811a3abc775ab6332445a77701) before calculation, [the visibility challenge](https://github.com/s0m3body-github/relative-infinity-project/commit/67f1b9c5331a28c2df2acaab93c885c452114ab1) after the price calculation and [the shared reserve prediction](https://github.com/s0m3body-github/relative-infinity-project/commit/85b97afceb6bca6a30e0f2e5c79471593ec63def) before either reserve study.

| Study | Working pin | Entries with reduction | Complete evidence |
|---|---|---:|---|
| agency-priced | f93bf06d | 68 | [Rational records and exact values](priced.json) |
| agency-contracts | 7d374f1e | 74 | [Frozen decisions at withheld prices](contracts.json) |
| agency-tapecost | 951deb4a | 42 | [Coordination bounds and constructions](tapecost.json) |
| agency-reserves | 054694e6 | 98 | [Needs and route exchange](reserves.json) |
| agency-inspect | b83b8217 | 98 | [Diagnosis paid from the cell](inspect.json) |

All 380 scheduled entries completed, 25 on Brain, 160 on D1 and 195 on D2. The last review includes all 17 tests. No review flags fired. That status includes wrong decisions and unproductive spending. The simulations have no new measurements, neural tissue or physical quantum hardware. All inputs to learning are synthetic. No changes to the common physical laws or measurement routing.

## Reproductions and challenges

* [Exact calculations](price_study.py) count 16,200 combinations of probe rates, report biases, independent noise and rewiring. The raw coin counterexample survives. Seven gate rates, horizons one through 32 and every block length up to the horizon gave 3,696 comparisons of exact dynamic programming against the [block law](math.md#how-long-must-a-choice-stand). No disagreement.
* [Later inputs](dependence.py) use all 64 deterministic joint maps, every two-map mixture on five nontrivial masses at five visibilities (50,400 cases), 5,120 dense tests, and both mask constructions on 129 biases for each visibility. Direct averaging over settings and signs checks the conditional statistic. The worst equality residual was $8.89\times10^{-16}$ or less. Inequality tolerance was $10^{-12}$. The finite samples challenge the proof. Only the argument covers arbitrary tapes. Complete refresh uses the earlier definition of resampling with the first outcome fixed.
* The [contract experiment](policy.py) compiles the report and service responses from the previous [classifier](../deliberation/learner.py) at the conflict and aligned cues with unit weights. The classifier is held fixed. One population of $n$ eight-use episodes trains the ordinary program. Each of 256 programs is evaluated on that same population, starting on line zero. An eight-bit table indexed by address, current receipt and an ever-received latch chooses the next address. The training algorithm takes the first maximum of total receipts. A separate $n$ preparations calibrate both diagnostic operations and every allowed initialization, including the adaptive latch. Replayed gate and selector histories across alternatives are a supplied training resource. No paired trial identifiers, hidden line or gate probabilities reach the deployed decoder.
* For each ordinary prefix and each commitment rule the controller estimates income with and without a slot. The paid choice maximizes the empirical sum over movements separately for each provisional report. The initial address and allowed memory depend on that report and the movement. **The prices** 1, 0.4 and 0.25 enter only after these estimates freeze. Horizons, action spaces and examples of both commitment rules occur in training. Each trial compares the frozen policy with always and never testing and with an independent optimum. A tie skips purchase. The evaluator integrates over all hidden alternatives. Training accuracy and held-policy value are separate.

| Episodes per cohort | Correct purchase decisions | Optimal net income within $10^{-12}$ | Largest regret | All eight fixed choices correct at price 1 |
|---:|---:|---:|---:|---:|
| 64 | 1,043/1,152 | 938/1,152 | 0.914063 | 11/24 |
| 1,024 | 1,142/1,152 | 1,142/1,152 | 0.037394 | 24/24 |
| 8,192 | 1,152/1,152 | 1,152/1,152 | 0 | 24/24 |

At the largest budget all 24 seeds selected table 169. Its bits prescribe alternating after misses until the first deposit and then staying, including subsequent misses. All 24 learned to flip for either report before three locked uses. At price one they skipped for one and two locked uses and bought for three through eight. They skipped at every adaptive horizon. Forced diagnostic access before three fixed uses gives 2.4609375 expected deposits before charging. A matched unrelated movement or replacement of the report at decoding reduces this to 1.3125, equal to skipping before charges.

## Negative controls and resource ledger

[Reserve calibration](reserves.py) uses eight reserve rows, three commands including passive on ordinary wiring, then three wiring conditions by three commands at full supply. This takes $33n$ cell preparations plus two common polarity references per fit. Under balanced exploration each directed command has the same exposure count. Disconnect by using a balanced shuffled pulse deck for each command. A separate control replaces the port map with that uninformative calibration before use. This tests a missing informative record. No dynamical delay is simulated.

| Samples per condition | Correct first refill and exchange | Correct on all four combinations | Paid choices when disconnected | Correct paid diagnostic decisions at (5,3) | Attained optimum there |
|---:|---:|---:|---:|---:|---:|
| 32 | 28/32 | 22/32 | 20/128 | 29/32 | 26/32 |
| 256 | 32/32 | 31/32 | 4/128 | 32/32 | 32/32 |
| 4,096 | 32/32 | 32/32 | 0/128 | 32/32 | 32/32 |

The last two columns concern the [separate uncertain-switch study](inspect_cell.py). It repeats the same reserve calibration with the same seeds and adds $18n$ well supplied cells for the live and independent diagnostic lines, with matched preparations across alternatives. Across 96 fits this uses 7,154,688 cell exposures excluding references. The two studies share training histories. Count no duplicate confirmation. The score is a probability calculated over the full finite law, conditional on the frozen policy. No shock outcomes from the tests are supplied during learning.

At (5,3), reversing sensor alignment after calibration cuts the largest group's mean from 0.71875 to 0.28125. At (7,3) the corresponding change is 0.953125 to 0.296875. At that second state 30, 27 and 28 of 32 fits at increasing budgets spend after training with an unrelated switch. The exact terminal values tie. There is no charge for a surplus unit left unused in the score. At (5,3), where expenditure actually hurts, those counts fall from 13 to zero and stay at zero.

Assumed free resources include the external controller's computation, the calibration copies, clocks, stable estimates, pulse provisioning, reset and access to current reserve readings. Cell diagnostics and commands are charged explicitly. A terminal silence is counted externally. No dead cell updates itself. No measurement of experience or intelligence enters the loss.

## Context and reproduction

[Callaway and colleagues](https://arxiv.org/abs/1711.06892) study learning to select computations. The reserve and disconnection controls draw on [Balleine and Dickinson](https://www.sciencedirect.com/science/article/pii/S0028390898000331) on instrumental action and [Keramati and Gutkin](https://pubmed.ncbi.nlm.nih.gov/25457346/) on homeostatic reinforcement learning. For total correlation see [Austin](https://arxiv.org/abs/1809.10272). No claim of mathematical priority follows from these comparisons.

With Python and NumPy from the repository root, an independent reader can run the tests and rebuild the reviews using the issued grids. The JSON files preserve the full inputs, source digests and per-trial rows. Compare the audit fields separately from scheduler provenance.

~~~sh
python3 -m unittest discover -s foundations/agency/reasons -t .
~~~

~~~python
import importlib
import json
from pathlib import Path

for short, module in (("priced", "price_study"), ("contracts", "policy_study"),
                      ("tapecost", "depend_study"), ("reserves", "reserve_study"),
                      ("inspect", "inspect_study")):
    path = Path("rip_queue/studies") / f"agency-{short}.json"
    parts = json.loads(path.read_text())["stages"][0]["grid"]["part"]
    lab = importlib.import_module("foundations.agency.reasons." + module)
    audit = lab.review({k: lab.evaluate(k) for k in parts})
    print(short, audit)
    assert not audit["flags"]
~~~
