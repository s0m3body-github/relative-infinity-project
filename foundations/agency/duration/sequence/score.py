"""Aggregate only. Run as a module with a directory of verified inputs."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import chain
import json
from pathlib import Path
import sys

from . import bounds, data, events, trials

LABELS = (*bounds.TESTS, "both")
PARTS = (
    "first",
    "last",
    "timing1",
    "timing5",
    "timing10",
    "timing20",
    "reverse",
    "old",
    "exp1",
    "exp2",
    "match",
    "sources",
    "ceilings",
)


def hits(blocks, totals, ms=0, screen=False, reverse=False):
    counts = [0] * 4
    for rows in blocks:
        for r, available in zip(rows, trials.opportunities(rows)):
            if not r.y or (screen and r.trimmed):
                continue
            a, b, c = bounds.readout(r.x, r.y, totals, ms)
            if reverse:
                # The exact opposite of each binary comparison and of full rank.
                a, b, _ = bounds.readout(tuple(-v for v in r.x), r.y, totals, ms)
            for i, hit in enumerate((a, b, c)):
                counts[i] += hit and available[i]
            counts[3] += b and c
    return tuple(counts)


def describe(people, totals, infer=False, **kwargs):
    runs = len(people[0])
    if not all(len(p) == runs for p in people):
        raise ValueError("unbalanced runs")
    records = [hits(p, totals, **kwargs) for p in people]
    result = {}
    for test, values, n in zip(LABELS, zip(*records), (9, 18, 6, 18)):
        unit = n * runs
        rate = sum(values) / (len(values) * unit)
        row = dict(
            hits=sum(values),
            assigned=len(values) * unit,
            rate=rate,
            min_hits=min(values),
            max_hits=max(values),
        )
        if infer and test in bounds.TESTS:
            row["crossings"] = []
            for bonus in (0, 5, 10):
                decision = bounds.decision(test, 3 * runs, len(people), bonus)
                row["crossings"].append(sum(h >= decision["threshold"] for h in values))
            t = bounds.tails(test, 3 * runs)
            row["tail_range"] = [float(t[max(values)]), float(t[min(values)])]
            row["leave_one_out"] = [
                (sum(values) - v) / ((len(values) - 1) * unit)
                for v in (max(values), min(values))
            ]
        result[test] = row
    return result


def signatures(attempts):
    return Counter(
        (r.key, tuple(round(v * 1000) for v in r.y)) for r in attempts if r.y
    )


def match(rda, logs):
    # Compare multisets. Ignore person, run, and trial labels across deposits.
    recovered, _ = trials.recover(logs)
    report = signatures(chain.from_iterable(chain.from_iterable(recovered)))
    old, _ = trials.table(rda, "old")
    original = signatures(chain.from_iterable(chain.from_iterable(old)))
    c = data.read(rda, "meg")
    groups = defaultdict(list)
    for i, subject in enumerate(c["subj"]):
        if data.number(c["n_item"][i]) == 3:
            groups[subject, c["trial"][i]].append(i)
    current = Counter()
    for ids in groups.values():
        ids.sort(key=c["position"].__getitem__)
        if [c["position"][j] for j in ids] != [1, 2, 3]:
            continue
        x, y = [tuple(c[k][j] for j in ids) for k in ("itemDur", "estim")]
        if len(set(x)) == 3 and min(x) > 0 and min(y) > 0:
            key = trials.TOTALS.index(c["seqDur"][ids[0]]), tuple(
                sorted(x).index(z) for z in x
            )
            current[key, tuple(round(v * 1000) for v in y)] += 1

    def overlap(other):
        press = Counter()
        null = Counter()
        for (key, t), n in other.items():
            press[t] += n
            null[(key[0], tuple(2 - z for z in key[1])), t] += n
        y = Counter()
        for (_, t), n in report.items():
            y[t] += n
        return dict(
            available=sum(other.values()),
            equal=sum((report & other).values()),
            presses_only=sum((y & press).values()),
            opposite=sum((report & null).values()),
        )

    return dict(
        valid_first=sum(report.values()), old=overlap(original), meg=overlap(current)
    )


def ceilings():
    return dict(
        tests={
            t: [bounds.decision(t, 24, 23, b) for b in (0, 5, 10)] for t in bounds.TESTS
        },
        order_by_states=[
            bounds.decision("order", 24, 23, states=k)["expectation"]
            for k in range(1, 7)
        ],
        joint_by_states={
            str(k): float(sum(Fraction(min(r, k), r) for r in range(1, 19)) / 18)
            for k in (1, 2, 3, 4, 5, 6, 18)
        },
    )


def part(key, rda, logs):
    if key == "ceilings":
        return ceilings()
    if key == "match":
        return match(rda, logs)
    if key == "sources":
        fields = (
            "subjects",
            "rows",
            "trials",
            "trial",
            "lengths",
            "report",
            "order_counts",
            "repeated_schedules",
            "beyond_block",
            "inconsistent_ratio",
        )
        tables = {
            n: {k: v for k, v in data.inspect(rda, n).items() if k in fields}
            for n in data.FILES
        }
        checks = events.inspect(logs)
        return dict(
            tables=tables,
            events={
                k: checks[k]
                for k in (
                    "digest",
                    "subjects",
                    "runs",
                    "trial_counts",
                    "distinct",
                    "repeats_after",
                    "repeated_lists",
                )
            },
        )
    if key in data.FILES:
        people, totals = trials.table(rda, key)

        def counts(screen):
            return list(
                map(sum, zip(*(hits(p, totals, screen=screen) for p in people)))
            )

        return dict(
            people=len(people),
            blocks=sum(map(len, people)),
            totals=totals,
            hits=counts(False),
            screened=counts(True),
        )
    if key not in PARTS:
        raise ValueError(key)
    people, audit = trials.recover(logs, last=key == "last")
    if key == "first":
        return dict(audit=audit, scores=describe(people, trials.TOTALS, infer=True))
    ms = int(key[6:]) if key.startswith("timing") else 0
    if key == "last":
        return dict(audit=audit, scores=describe(people, trials.TOTALS))
    rows = describe(people, trials.TOTALS, ms=ms, reverse=key == "reverse", infer=True)
    return dict(
        hits=[v["hits"] for v in rows.values()],
        crossings=[rows[t]["crossings"][0] for t in bounds.TESTS],
    )


def collect(parts):
    if set(parts) != set(PARTS):
        raise ValueError("incomplete comparison")
    summary = parts["first"]
    if parts["sources"]["events"]["digest"] != trials.EVENT_HASH:
        raise ValueError("different marker set")
    if parts["match"]["valid_first"] != summary["audit"]["slots"]["ok"]:
        raise ValueError("response denominator")
    previous = [r["hits"] for r in summary["scores"].values()]
    for m in (1, 5, 10, 20):
        current = parts["timing" + str(m)]["hits"]
        if any(x > y for x, y in zip(current, previous)):
            raise ValueError("nonmonotone robustness")
        previous = current
    return parts


if __name__ == "__main__":
    root = Path(sys.argv[1])
    print(
        json.dumps(
            collect({k: part(k, root, root) for k in PARTS}), indent=2, sort_keys=True
        )
    )
