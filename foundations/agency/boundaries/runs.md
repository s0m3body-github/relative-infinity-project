# Coupling, delayed records and intervention trials

[Overview](README.md) · [First protocol](protocol.md) · [Follow-up protocol](query-protocol.md) · [Inventory](inventory.json)

27 December 2026. Working revisions indicate the internal order of registration and tests. The public checkout contains their joint source and evidence. These are mathematical experiments with exact bit operations. The cost and boundary claims are conditional on the specified interventions.

| Scheduler study | Working pin | Jobs | Evidence |
|---|---|---:|---|
| agency-path | `f83a43fd` | 36 | [Single and paired observations, live rank, first possible repair](path.json) |
| agency-contacts | `0ca600e5` | 35 | [All schedules, permutations, mirrored copies and issued test failure](issued/contacts.json) |
| agency-recorder | `3b1623a5` | 29 | [Clocked collection, late questions and damaged tapes](recorder.json) |
| agency-queries | `36887866` | 68 | [Independent intervention enumeration, corrected test and earlier replays](queries.json) |
| architecture-review | `36887866` | 11 | [Identical regression extract](../regression.json) |

All 179 jobs completed on their first scheduler attempt on Brain (33), D1 (73) and D2 (73). Seven completed jobs carry gap verdicts. Two are the original contacts test and its reduction. Five are the two historical measurement replays, two priority comparisons and their final review. Execution, agreement with a mathematical prediction and experimental confirmation are distinct.

## Sequence and adverse controls

* `925aab47` fixed the first protocol and tests. `path` compares the local update, ranks of viewing rows and actual first replacement sample with the polynomial predictions. A row is independent of a lost sample exactly when its expansion in the first $n$ sample rows omits that basis vector. The full-rank endpoint basis makes this test exact. An omission that never returns is established by the recurrence, beyond the finite search.
* The contacts study uses 16 bit planes per site. It checks every six-launch calendar in both directions at four delays. The controls include identical preparations, duplicated signals, local versus physical bit flips, changing drives, a stopped clock and an intentionally nonlinear law. See `results.controls.samples` for response masks and **all** compatible partitions of the selected examples. A mask uses the low four bits for sites 1 through 4. In the aggregate `ties-k` counts final snapshots admitting $k$ partitions. The `journey` count is a possible physical route, independent of parity cancellation.
* In the original test of a hidden product term, the unit test passed a mutable list into a comparator cached by immutable key. That call raised `TypeError`. The separate enumeration used a tuple and returned 15 proposed versus two actual partitions. `b54dfc3e` preserved the [issued caller](issued/test_contacts.py.txt), corrected just that argument, and registered the next study. To verify the original reduction's `test_contacts.py` digest, use the issued file. All other source entries retain their original paths. The subsequent study reran all 13 new unit tests, including the corrected counterexample. No propagation law was changed to obtain this result.
* The recorder takes one local challenge and committed action per tick. The full-word test uses a separate bit position for every initial word up to 16 sites. At larger sizes individual pulses exercise the linear evolution. The observer input to `read` is the detached tape alone. The extra argument `broken` is an imposed fault. Recovery, late-arriving information, reversed order, damage and tape restoration are checked independently.
* The intervention study compares the evaluation nullity with a separate enumeration of nonlocal truth tables by finite differences. It covers both geometries and three degrees on all possible subsets of four-bit preparations. It also checks 144 settings on longer or truncated paths, 25 prior unit tests and the entire [previous forecast comparison](../forecast.json), including all 64 delivery masks and 16,777,216 contexts. All comparisons passed.
* The architecture review ran 1,070 simulator tests and 140 study tests. The extract with experiment IDs, modes and flags, intervention credit, measurements, tests and source digests matched [the earlier file](../regression.json) byte for byte with the same serialization. Of 45 versioned studies 42 verify archives and three run fresh calculations. Eight retain adverse flags. No simplification earned credit. Both fresh measurement replays keep 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only cases. Stage survival matches all 261 historical case digests. Ideal retains the three earlier numerical differences in `stanford-ring-bragg-narrow`, `three-cloud-gravity-phase` and `tungsten-source-phase`. None tests subjective experience.

## Reproduction

On project nodes use the named [studies](../../../rip_queue/studies/) with their paired recipes. For independent reproduction from the repository root use the [project environment](../../../rip_queue/requirements.lock). These calls use the same trial and review functions without a running scheduler. The corrected test is expected to pass. In a separate disposable copy, substituting the issued caller reproduces the recorded exception.

```sh
python3 -m unittest discover -s foundations/agency/boundaries -t . -p 'test_*.py'
python3 - <<'PY'
from importlib import import_module

for study in ("path", "contacts", "recorder", "queries"):
    m = import_module("foundations.agency.boundaries." + study + "_study")
    rows = {p: m.evaluate(p) for p in m.PARTS}
    audit = m.review(rows)
    assert not audit["flags"], audit
    assert not any(row["flags"] for row in rows.values())
    print(m.NAME, audit)
PY
```

Compare numerical counts and the example witnesses after JSON serialization. JSON object keys encode numeric indices as strings. The issued contacts reduction should differ in the test flags and their review. The previous report controls use only the fixed published selections. No new clinical data or calibration was introduced.
