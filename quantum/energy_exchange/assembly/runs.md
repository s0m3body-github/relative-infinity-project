# Checks and reproduction

[Study](README.md) · [Dependency inventory](inventory.json) · [Shared verification](../../../simulator/lab/README.md)

## Order of the investigation

The aims are reconstruction of a measured experiment and a theoretical test of how much state a local law must retain. Under the [six evidence levels](../../../simulator/programme.md#keep-two-assessments), the partial two-body comparison lacks a complete level 1 score. Two equivalent coordinate descriptions check the calculation. The three-body results are mathematical predictions within specified models. No independent three-body observation, withheld experimental transfer, shared assumption removal or change to the historical score is claimed. Originality and independent physical verification remain open.

The original [protocol](protocol.md) was pushed [before the first trial](plan-push.json). The measured figure was known. The collision, phase, node and energy tests developed successively. These are development studies. Each screen retains its negative controls. GitHub push metadata dates the relevant plans, without certifying independent discovery.

| Study | Working pin | Jobs including review | Retained evidence |
|---|---|---:|---|
| assembly-collision | a661733e | 104 | [Plan](collision-plan.md) · [event](collision-push.json) · [data](encounters.json) |
| assembly-phase | 39a099eb | 65 | [Plan](phase-plan.md) · [event](phase-push.json) · [data](phases.json) |
| assembly-survival | ba223761 | 34 | [Plan](survival-plan.md) · [same event](phase-push.json) · [first attempt](survival-first.json) |
| assembly-survival | 7172c493 | 34 | [Two corrections](selection.md) · [rerun](survival.json) |
| assembly-node | 93c7a916 | 43 | [Plan](node-plan.md) · [event](node-push.json) · [data](nodes.json) |
| assembly-walk | 9debe95e | 39 | [Original protocol](protocol.md) · [data](walks.json) |
| assembly-filter | 6abd9fd8 | 36 | [Plan](filter-plan.md) · [event](filter-push.json) · [data](filter.json) |
| assembly-print | abcd5db6 | 26 | [Diagnostic plan](filter-plan.md) · [data](printed.json) |
| architecture-review | abcd5db6 | 11 | [Identical extracted record](../../../foundations/agency/recognition/regression.json) |
| assembly-limit | d8ec4e84 | 25 | [Plan](limit-plan.md) · [event](limit-push.json) · [data](limit.json) |
| assembly-size | a71dfb2c | 10 | [Fixed-input check](size_study.py) · [data](size.json) |

The two-law ratio was [derived during the bandwidth run](bandwidth.md) and [pushed](https://github.com/s0m3body-github/relative-infinity-project/commit/6f9230b5ee225e7a1c1accb31feab50be48cc00e) before the longer-flight tests. The last size study responds to visible seam weight in those tests. The 25-job limit study and ten-job size study use unchanged propagation and readout. The shared review preceded these two extra grids. No shared code or measurement routing changed.

### Numerical checks

For three particles the kinetic operator has norm at most six. Add the extrema of the diagonal potential for a spectral enclosure. For altered hopping use [row sums](energy_filter.py). In an enclosure with midpoint $b$ and half-width $a$, use Chebyshev polynomials on $(H-b)/a$ with coefficients $2(-i)^j J_j(at)e^{-ibt}$, halving the zeroth term. For degree $m$, $x=a\max|t|$ and $\alpha=\operatorname{arcosh}((m+1)/x)$ the omitted norm on a unit vector is at most

$$
\frac{2\exp[x\sinh\alpha-(m+1)\alpha]}{1-e^{-\alpha}}.
$$

Indeed shift the Fourier contour for each Bessel coefficient to get $|J_j(at)|\le\exp(x\sinh\alpha-j\alpha)$ and sum the geometric majorant. This controls series truncation only. Floating arithmetic, orbital truncation, bandwidth, finite flight, ring returns and imperfect measurements are distinct. The numerical validation includes

* Four [collision tests](test_collision.py), with an independent full three-coordinate sparse exponential on a small ring, both signs, dispersion and projection. Selected backward evolutions in the original suite return within $1.19\times10^{-13}$ in norm.
* Four [phase tests](test_phase.py) including explicit partial traces, free focusing, odd and complex superpositions. Four [node tests](test_node.py) include the independent constraint residual and unchanged propagator. Maximum invariant discrepancy in the node grid is below $3.4\times10^{-13}$.
* Five corrected [survival tests](test_survival.py). Preserve the earlier failing assertion and the original normalization at [the first public code revision](https://github.com/s0m3body-github/relative-infinity-project/tree/3f6837bc3ac6720d05de188ad961eb2429d7ad45/quantum/energy_exchange/assembly).
* Four [walk tests](test_walk.py) and three [print diagnostics](test_print.py). These retain the failed independent comparisons and the first printed-theory mismatch. A computational check can pass with a physical discrepancy.
* Four [filter tests](test_filter.py) include an independent sparse propagator, odd-state control and signed local residual. Direct substitution uses 36 combinations of momenta, laws and signs. The largest defect-formula, off-origin or independent small-ring discrepancy is below $3.6\times10^{-14}$.

The shared review ran 1,070 simulator tests and 140 associated tests. Its extracted comparison record matches the linked regression file byte for byte. For each of two preparations 261 cases and 9,284 observations gave 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. Both match 258 case digests. The other three are the documented [Stanford narrow, three-cloud and tungsten-source arithmetic variants](../../../simulator/lab/phase-replay.json). Both measurement and both priority jobs and the combined review retain gap verdicts. There are 52 open targets per preparation, eight flagged experiments among 45 and no removal credit.

## Reproduce

Use the [scheduler definitions](../../../rip_queue/studies/) and [dependencies](../../../rip_queue/requirements.lock). The archived data contain every trial, parent digests, code and input digests, reduction and flags. The public tree omits the original figure streams. To regenerate that input in a reproduction checkout use qpdf and GNU base64. The script checks the exact PDF hash before extracting streams. All other assembly inputs are in the tree.

```sh
mkdir -p build/atom-history
curl -fLsS https://arxiv.org/pdf/1409.3100 -o build/atom-history/walks.pdf
d=quantum/energy_exchange/assembly
bash "$d/prepare.sh" build/atom-history/walks.pdf > "$d/figure-input.txt"
```

For independent reproduction, the following is the body of the corresponding calculations in a compute environment. In the project use the scheduler for all scientific execution. The last three grids are substantial. Allow for floating arithmetic and local optimizer differences, especially near zero. Compare absolute deltas for weak channels. Keep source records and raw discrepancies intact when changing libraries.

```python
from importlib import import_module
from pathlib import Path
import json

root = Path("quantum/energy_exchange/assembly")
for name, record in [
    ("collision", "encounters"), ("phase", "phases"), ("survival", "survival"),
    ("node", "nodes"), ("walk", "walks"), ("print", "printed"),
    ("filter", "filter"), ("limit", "limit"), ("size", "size")
]:
    module = import_module("quantum.energy_exchange.assembly." + name + "_study")
    saved = json.loads((root / (record + ".json")).read_text())
    rows = {k: module.evaluate(k) for k in module.PARTS}
    audit = module.review(rows)
    assert rows.keys() == saved["results"].keys()
    assert not audit["flags"] and all(not row["flags"] for row in rows.values())
    print(name, "new", audit, "archived", saved["audit"])
```

The study-local unit tests run in the corresponding scheduled test parts. The shared architecture suite does not include them. A public checkout reproduces the earlier failed survival calculation using its issued code together with the original protocol and event receipt.
