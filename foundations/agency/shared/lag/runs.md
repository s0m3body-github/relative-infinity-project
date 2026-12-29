# Evidence and reproduction

[Study](README.md) · [Proofs](proof.md) · [Faults](faults.md) · [Dependency inventory](inventory.json)

29 December 2026 UTC. This is a theoretical investigation of a proposed obstruction and an explicit controller. These calculations are internal checks. There are no measured rates, empirical validation, human verification or claims of mathematical priority.

## Registered comparisons

* [Original protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/09d530b5) preceded the synchronous census, known lag tests and fault search.
* [Unknown delay](https://github.com/s0m3body-github/relative-infinity-project/commit/bbe0ee1b) followed the synchronous census. It preceded the adaptive search.
* [Reversal and overlap](https://github.com/s0m3body-github/relative-infinity-project/commit/0d4742e0) followed the short-deadline and fault results. The first overlap prediction failed at every tested lag pair. The [corrected derivation](proof.md#3-unknown-positive-delay-fixed-commands) records the error. Both exponents remain in the comparison. The prepared-source storage bound is an analytical consequence added after the runs.

| Study | Jobs including tests and review | Exact checks |
|---|---:|---|
| [agency-lagports](lagports.json) | 34 | [All aligned gates](ports_study.py) on two and three bits, identity class on four, monotonicity and reversibility |
| [agency-lagtime](lagtime.json) | 50 | [Timed physical replay](delay_study.py) with actual delayed bits, all earlier fixed schedules one round short and natural feedback |
| [agency-lagfault](lagfault.json) | 34 | [All canonical schedules](fault_study.py) of lengths 5–11, 64 designs and one-bit correction |
| [agency-lagsearch](lagsearch.json) | 50 | [Minimax policies](search_study.py) on four gates and 48 pairs confusable in the larger class |
| [agency-lagoverlap](lagoverlap.json) | 38 | [Independent path counts](overlap_study.py), direct probability regression, independent donor and physical frame errors |
| [agency-lagreverse](lagreverse.json) | 62 | [Maximal recoverable component](reverse_study.py), both orientations by exchange, later correction and record erasure |

All 268 jobs at the six final revisions completed. Their dependent reviews have empty flags. The scratch line, clock, masks, hypothesis set and decoder are part of the specified equipment. Trial inputs provide the gate menu. Diagnostic logic, reversible switching of the line and reliable control memory are supplied. No energy or neural model was fitted.

## Resource ledger

* One round includes two ticks, one outward input and one return bit per gate, one common emission and optionally a right-arm delay line of $d$ bit positions with preloaded values. A fixed diagnosis uses $d+4$ rounds including its baseline. Extra time for preparing preloads and changing which arm is delayed is unpriced.
* Known delay requires a timed store for left replies, a schedule index, a comparator, four persistent answer bits and the usual input and output ports. Full correction of an arbitrary gate after isolation requires sixteen distinguishable records. Protection against corrupted output bits uses a longer record and a nearest-string decoder.
* For unknown lag, one transparent implementation stores the last $D$ inputs and left replies, a startup count and up to $16D$ candidate flags. Each predicted queue can be reconstructed from that history. It also needs logic to score the three commands, update candidates and store the acquired answer. A candidate is a hypothesis, never an externally loaded installation label.
* The two-phase guarantee uses two diagnostic sequences, recharging the line and keeping the first two-bit result while learning the second. The readout clock, energy for transport, processing per tick and physical gate realization remain open. No full-size living system is assumed.

## Independent replay

From the repository root with Python 3.11 or later, the following verifies the issued source digests, regenerates all component trials and checks their reductions. The public data omit private queue receipts. The replay needs only the Python standard library.

~~~sh
python3 -S - <<'PY'
import hashlib, importlib, json
from pathlib import Path

for name in ("ports", "time", "fault", "search", "overlap", "reverse"):
    mod = "delay" if name == "time" else name
    study = importlib.import_module("foundations.agency.shared.lag." + mod + "_study")
    saved = json.loads(Path(study.__file__).with_name("lag"+name+".json").read_text())
    for path, digest in saved["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest, path
    rows = {k: study.evaluate(k) for k in ["tests", *study.PARTS]}
    assert json.loads(json.dumps(rows)) == saved["results"], name
    assert json.loads(json.dumps(study.review(rows))) == saved["audit"], name
    assert not saved["flags"]
    print(name, "matched")
PY
~~~

For the original register controls see [joint alternatives](../runs.md). A replay on the same implementation checks reproducibility. It supplies no independent physical evidence.
