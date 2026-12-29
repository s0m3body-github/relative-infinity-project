# Evidence for learning without supplied odds

29 December 2026 UTC. [Findings](README.md) · [Derivation](math.md) · [Dependencies](inventory.json)

## Sequence and scope

The eight [preceding receipts](../receipts/runs.md) matched the collected summaries before this extension. The six final reductions below include 411 scheduled entries across Brain, D1 and D2 including the test rows and reviews. Two earlier attempts add 133 entries. The repeated cases are checks and corrections. All studies are mathematical diagnostics.

| Plan at issue | Final archive | Scheduled entries | Test cases in the final test row |
|---|---|---:|---:|
| [One lifetime](https://github.com/s0m3body-github/relative-infinity-project/commit/9e74f35aade6d1981be526857286773b564e6c54) | [Prevalence and regret](oddsprior.json) | 99 | 6 |
| [Protection](https://github.com/s0m3body-github/relative-infinity-project/commit/87a6e6ee2a4e9f9bec79c4d0df10cc0ab946b2b0) | [Every nonnegative association](oddssafe.json) | 99 | 6 |
| [Finite lotteries](https://github.com/s0m3body-github/relative-infinity-project/commit/88c1072f0cad249f1fbb444da8169bd297f12145) | [Order and bits](oddscoin.json) | 47 | 2 |
| [Receiver costs](https://github.com/s0m3body-github/relative-infinity-project/commit/87a6e6ee2a4e9f9bec79c4d0df10cc0ab946b2b0) | [Paid practice](oddsbody.json) | 66 | 6 |
| [The first erasure cut](https://github.com/s0m3body-github/relative-infinity-project/commit/d9df475e2fced286fe1d5a8e68f5968e080a638d) | [Binary storage and reserve timing](oddsbit.json) | 66 | 5 |
| [Local replay](replay-plan.md) and [protection after the first replay](https://github.com/s0m3body-github/relative-infinity-project/commit/92d3537e54151e895b9b58db94b8fb040d33afc3) | [Installed rules and protection](oddstable.json) | 34 | 6 |

The final archives have no flags. Each contains the scientific rows, audit, named input digests and pinned runner inputs. The first-issue sources below can be substituted in a separate reproduction directory using their recorded names. Keep the final directory intact.

## Reading the evidence

**Free practice.** Each row from 0 to 96 includes guaranteed and mortal replies. The displayed columns in the first audit give worst stable regret, last sign with a distinct empty flag, worst regret after independent redraw, total variation and the lower endpoint of the finite Bayes risk. With 96 mortal opportunities these are 0.44941091, 0.72972973, 0.85019636, 0.44096864 and 0.10861033. Guaranteed replies give 0.42999264 stable regret. The protected rule at 96 mortal opportunities has sensitivity 0.26551520 and worst stable regret 0.68362120. The adverse coupling at prevalence 3/4 raises its loss to 0.81637880. Distinguish the free observer's empty flag from the paid fixed-schedule overwrite control initialized negative.

**Finite lotteries.** Keys start with g for guaranteed or m for mortal replies, then two digits for length and one for fair bits. In each witness the pair indexes positive and negative counts. The integer gives the number of enabled tape values, counting permutations separately only for the ordered arm. Omitted entries are zero. With one slot and eight fair bits the best exact sensitivities are 1/64 and 7/512. At m032 the optimum rises from 21/2048 for counts to 147/4096 in order. At m024 ordered words give 35/2048 while counts give zero. No strictly responsive zero-bit table was found for guaranteed receipts through 20 slots with counts or eight slots in order. See [the scope](coin-plan.md) for all other finite limits.

**Paid practice.** Keys concatenate price, copy flag, trusted pilot flag and energy. Subkeys give maintenance and practice slots. The oracle values and gaps are rational. The supporting odds are a certificate chosen by optimization. The recorded width counts undominated vertices, with maxima 7, 10, 7 and 7 for the one-unit price. Full ordered and count-only frontiers agree under forced purchases. The schedule comparison includes every subset of slots, even plans that can become unaffordable. The unrestricted agent may always skip. An adaptive agent limited to one purchase can condition on reserves before buying. The separate two-slot audit's field named one describes a single **prescheduled** purchase or none. It has a different restriction.

**Memory and timing.** The two-slot audit's gap keys give energy, maintenance, copy and trusted pilot. Pool withholds the first sign and silence from the second buying decision while retaining them for final use. It ties full access in all 256 cases. Blank or presence alone loses six. Combining silence with negative loses four, with positive loses two. The best Boolean encoding ties full access in all cases. For (7,1) without copying combine silence with negative for noisy return and positive for trusted. Every other case on the full paid grid can match the optimum with at most one purchase. No optimization here prices the controller's internal logic or establishes a general bound on long-lived memory.

**Installed rules.** Table and blind each have one row per practice regime. The columns are contrast under deployment 0 and 1, original survival, expected paid encounters, pilot probability, death during practice, and probability of reaching deployment after multiple purchases. The additional tally has no route into the controller. Scores compare the linked and independently shuffled practice regimes to an optimized skipper at the same supporting odds. Conditional changes in survival concern the particular tied programs shipped. Three examples include reached program entries. A protected mixture uses the recorded weight of the learned program and the remaining weight on the listed blind extreme. The weights on learning ranged from 1126400/1225773 to 5440/5447. Both supporting slopes occurred with trusted pilots, only 3/4 with noisy pilots.

## Two retained corrections

* [First protection attempt](issued/oddssafe.json), 99 scheduled entries. When every slack term vanished, the integer zero divided by the bin denominator became floating point. The equality failed on lengths one and two, the test row and the review. The [issued calculation](issued/safe.py.txt), [tests](issued/test_safe.py.txt) and [review](issued/safe_study.py.txt) are preserved. Starting the sum at rational zero fixes the type. The corrected calculation checks every earlier non-flag field and the exact dual bound.
* [First local replay](issued/oddstable.json), 34 scheduled entries. The [review](issued/table_study.py.txt) took the maximum of serialized decimal strings, reporting 100333. The [tests](issued/test_table.py.txt) missed this. The revised reduction orders exact contrast gains and then applies the common probability multiplier. The largest gain is 9/25600 at 101741. A direct regression compares those two cases. Every issued individual policy row matched exactly. The new protection test was registered after the common quarter threshold was visible.

## Reproduction

Use the full checkout at this issue. Standard Python from the root suffices. The shared scheduler studies prefix each archive stem with agency-. For a clean reproduction inside a scheduled job, compare scientific rows and audits independently of scheduler identifiers.

~~~python
import hashlib, importlib, json
from pathlib import Path

root = Path("foundations/agency/odds")
for name, module in (("prior", "prior"), ("safe", "safe"), ("coin", "coin"),
                     ("body", "finance"), ("bit", "cut"), ("table", "table")):
    archived = json.loads((root / ("odds" + name + ".json")).read_text())
    for path, digest in archived["sources"].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    study = importlib.import_module("foundations.agency.odds." + module + "_study")
    rows = {k: study.evaluate(k) for k in ["tests", *study.PARTS]}
    audit = study.review(rows)
    assert json.loads(json.dumps(rows)) == archived["results"]
    assert json.loads(json.dumps(audit)) == archived["audit"]
    assert not archived["flags"]
    print(name, "matched")
~~~
