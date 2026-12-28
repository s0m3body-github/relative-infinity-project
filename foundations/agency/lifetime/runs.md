# Single-lifetime evidence and reproduction

[Study](README.md) · [Decision model](math.md) · [Physical code](refill.md) · [Inventory](inventory.json)

## Order of the work

28 December 2026 UTC. Recollected the [previous five results](../reasons/runs.md) and matched each archive. Martin Hajduch supplied the note *Learning within one lifetime* and its Python checker, attributed to OpenAI ChatGPT for review. The previous checkpoint is [f3d83892](https://github.com/s0m3body-github/relative-infinity-project/commit/f3d83892a1894043c34ab71ffde0b2227910c9b4). The supplied code was replayed separately on D2. Both solvers and the proposed endpoint checks passed. The nine-round ceiling, one favourable short task, first energy code and long-deadline reversal are contributed targets. The intermediate refill prediction was prospective. No external specialist review or laboratory confirmation is claimed.

The [first design](https://github.com/s0m3body-github/relative-infinity-project/commit/931f31e21bf21cb85fb6373520bfae2f016e21c0) preceded that replay. The [boundary and learning plan](https://github.com/s0m3body-github/relative-infinity-project/commit/457833114f4c287c4ffa11140f72aa86d5801790) followed the first two studies. The [selection challenge](https://github.com/s0m3body-github/relative-infinity-project/commit/4c553f3fd93bcb6f94ab3a3b36017ad8016f9761) followed the eight-round comparison. The [wiring balance test](https://github.com/s0m3body-github/relative-infinity-project/commit/efbd8293f57b9dd68f0a23570f34356b9c6780b0) followed the selection result.

| Study | Working pin | Entries | Evidence |
|---|---|---:|---|
| agency-refill | c531250a | 119 | [75 stable and 42 changing cases](refill.json) |
| agency-birth | 6e3bc5e4 | 66 | [64 starts through nine rounds](birth.json) |
| agency-debit | 7f6a1709 | 27 | [Joint boundary and minimum expenditure](debit.json) |
| agency-venture, first issue | b82cd7d3 | 66 | [Two failed cases and blocked review](#saturation-failure) |
| agency-venture, repaired | 046a2c04 | 66 | [Forward distributions and quantized records](venture.json) |
| agency-unknown | b9234c84 | 66 | [Learning an uncertain rate](unknown.json) |
| agency-sieve | c67afe15 | 23 | [First-boundary information and prior score review](sieve.json) |
| agency-survivors | 5c06b012 | 17 | [Conditional survival and paid records](survivors.json) |

Seven accepted reductions cover 384 entries on Brain (20), D1 (172) and D2 (192), including the peer tests and reductions themselves. No final flags. The selection suite ran 19 tests and the balance suite added two. The issued failure and separate contributed replay are additional. This isolated study leaves shared laws, measurement routing and empirical scores unchanged.

## Saturation failure

The [issued quantizer](issued/forward.txt) assumed every finite posterior odds ratio had a unit numerator or denominator after reduction. Starting at (8,7) or (8,8) caused an exception on the branch that rounds the evidence. The review was blocked. The [issued driver](issued/risk_study.txt) and [original tests](issued/test_return.txt) remain available. On the other 62 starts all complete result rows matched after repair. The first test job passed but lacked the adverse cases.

A paid directed action from full reserves can produce (4,5) after **either** pulse. For a report of one, flip and command zero, a hit gives polarity odds 1:3. A miss gives 25:11. Starting one maintenance unit lower gives 1:9 and 73:17. The exact planner sums both routes. The [repaired controller](forward.py) compares squared odds with geometric midpoints between powers of eight. [Regression](test_return.py)

One level discards the record. Three levels store equal odds or the favoured side at 8:1. Larger odd sizes add certainties and then successively higher finite powers of eight. The controller replans as if its compressed posterior were exact. This is a tested approximation family. It gives no lower bound for arbitrary machines. At (3,8) the seven-level variant reaches the optimum and three levels give 3.353652%. At (8,7) and (8,8) none of the tested variants through 17 levels attains exact equality. All other starts matched with seven levels or fewer.

When polarity is known at birth, the eight-round score from (3,8) is 6.770177%. Replacing the first learned distribution by its reflection in the controller that first commands zero gives 0.283468%. Charging one unit at **each** boundary where the carried distribution differs from the original prior, while keeping the unpriced decision rule and updating on the depleted reserves, gives 0.223179%. This adverse intervention can itself terminate a history. The [balance study](balance.py) independently reoptimizes the first rule and continuation for a different tariff, a single charge to each first survivor for retaining a register.

## Scope and comparison

[Ross and colleagues](https://jmlr.csail.mit.edu/papers/v12/ross11a.html) describe Bayesian learning and planning under partial observation. Here a small, supplied hypothesis class permits exact finite updates from a survivor's records. [Riou, Honda and Sugiyama](https://arxiv.org/abs/2206.03019) study exploration with irreversible budget ruin. Here two reserves are coupled to information acquisition and the same reserve can carry evidence. Our fixed deadline and expected-round criteria differ from their survival-regret analysis. No general novelty claim follows.

The only update for a deployed individual uses its own permitted observations. Enumerating possible worlds is computation under a supplied prior. It draws no teaching signal from another life. Conversely the planner's priors, optimal search, precise timing and storage of estimates are genuine supplied capabilities. The held gate rates test transfer to unmodelled laws, with known analytical evaluation. They are synthetic controls.

## Reproduction

The Python modules use the standard library. Run from the repository root. The JSON files preserve the issued grids, source hashes and individual result rows. For an independent local reproduction of the seven current reviews use

~~~sh
python3 -S -m unittest discover -s foundations/agency/lifetime -t .
~~~

~~~python
import importlib
import json
from pathlib import Path

for short, module in (("refill", "mark_study"), ("birth", "birth_study"),
                      ("debit", "boundary_study"), ("venture", "risk_study"),
                      ("unknown", "gate_study"), ("sieve", "select_study"),
                      ("survivors", "balance_study")):
    grid = Path("rip_queue/studies") / f"agency-{short}.json"
    parts = json.loads(grid.read_text())["stages"][0]["grid"]["part"]
    lab = importlib.import_module("foundations.agency.lifetime." + module)
    audit = lab.review({k: lab.evaluate(k) for k in parts})
    archived = Path("foundations/agency/lifetime") / f"{short}.json"
    assert not audit["flags"]
    assert json.loads(json.dumps(audit)) == json.loads(archived.read_text())["audit"]
    print(short, "matched")
~~~

The last reviews use the earlier frozen summaries as inputs. Compare those source digests as well. To reproduce the first failure in a disposable copy, replace forward.py, risk_study.py and test_return.py with their same-named issued text and invoke risk_study.evaluate on h62 and h63 separately. Both should report the unexpected odds exception.
