"""Archive comparisons and exploratory joint scores by half of the schedule."""

from collections import defaultdict
from fractions import Fraction
from itertools import chain
import json
from pathlib import Path
import sys

from . import bounds, data, events, trials

PARTS = (
    "onset-old",
    "onset-meg",
    "offset-old",
    "offset-meg",
    "early",
    "late",
    "stress",
)
WINDOWS = (0.5, 1, 2, 5, 10, 20)


def maximum(left, right, tolerance):
    # Search for augmenting paths. The graph is sparse within each of 18 labels.
    adj = [
        [
            j
            for j, (d, e, f) in enumerate(right)
            if abs(a - d) <= tolerance
            and abs(b - e) <= tolerance
            and abs(c - f) <= tolerance
        ]
        for a, b, c in left
    ]
    matched = {}

    def place(i, seen):
        for j in adj[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in matched or place(matched[j], seen):
                matched[j] = i
                return True
        return False

    return sum(place(i, set()) for i in range(len(adj)))


def reports(rda, name):
    c = data.read(rda, name)
    ids = defaultdict(list)
    for i, subject in enumerate(c["subj"]):
        if data.number(c["n_item"][i]) == 3:
            b = c["block"][i] if "block" in c else 0
            ids[subject, b, c["trial"][i]].append(i)
    out = defaultdict(list)
    for indices in ids.values():
        idx = sorted(indices, key=lambda j: c["position"][j])
        if [c["position"][j] for j in idx] != [1, 2, 3]:
            continue
        x, y = [tuple(c[k][j] for j in idx) for k in ("itemDur", "estim")]
        if not (len(set(x)) == 3 and min(x) > 0 and min(y) > 0):
            continue
        scale = trials.TOTALS.index(c["seqDur"][idx[0]])
        out[scale, tuple(sorted(x).index(z) for z in x)].append(
            tuple(v * 1000 for v in y)
        )
    return out


def markers(logs, edge):
    # Rebuild the first occurrence by chronological position. Use the same
    # onset eligibility for both edges. Require a release for each offset.
    digest, runs = events.markers(logs)
    if digest != trials.EVENT_HASH:
        raise ValueError("unexpected archive")
    out = defaultdict(list)
    for items in runs.values():
        first = {}
        for trial in items:
            if any(
                k.startswith("rp_on/3_item/") or k in ("stim/3", "stim/4")
                for k, s in trial
            ):
                row = trials.event(trial)
                if row is None:
                    break
                first.setdefault(row.key, (row, trial))
        else:
            if set(first) != trials.KEYS:
                continue
            for key, (row, trial) in first.items():
                if row.reason != "ok":
                    continue
                presses = [
                    s for k, s in trial if k.startswith("response/" + edge + "/")
                ]
                if len(presses) == 4:
                    out[key].append(tuple(b - a for a, b in zip(presses, presses[1:])))
    return out


def overlaps(rda, logs, edge, name):
    x = markers(logs, edge)
    y = reports(rda, name)

    def count(w, rev):
        return sum(
            maximum(rows, y[i, tuple(2 - z for z in p) if rev else p], w + 1e-8)
            for (i, p), rows in x.items()
        )

    return dict(
        marker_count=sum(map(len, x.values())),
        table_count=sum(map(len, y.values())),
        matched=[count(w, False) for w in WINDOWS],
        opposite=[count(w, True) for w in WINDOWS],
    )


def probabilities(remaining, k):
    pmf = [Fraction(1)]
    for r in remaining:
        p = Fraction(min(k, r), r)
        pmf = [a * (1 - p) + b * p for a, b in zip(pmf + [0], [0] + pmf)]
    return pmf


def mean_tail(pmf, x):
    return min(
        [Fraction(1)]
        + [
            sum(pmf[j] * (j - a) for j in range(a + 1, len(pmf))) / (x - a)
            for a in range(len(pmf))
            if a < x
        ]
    )


def half(logs, key):
    people, _ = trials.recover(logs)
    offset = 9 if key == "late" else 0
    ms = 20 if key == "stress" else 0
    values = []
    for blocks in people:
        total = 0
        for rows in blocks:
            for r in rows[offset : offset + 9]:
                _, rank, scale = bounds.readout(r.x, r.y, trials.TOTALS, ms)
                total += rank and scale
        values.append(total)

    def limit(k):
        pmf = probabilities(list(range(18 - offset, 9 - offset, -1)) * 8, k)
        x = Fraction(sum(values), len(values))
        return dict(
            ceiling=float(sum(j * p for j, p in enumerate(pmf)) / 72),
            mean_upper_tail=float(mean_tail(pmf, x)),
        )

    return dict(
        hits=sum(values),
        assigned=len(values) * 72,
        rate=sum(values) / (72 * len(values)),
        one=limit(1),
        two=limit(2),
    )


def part(k, rda, logs):
    return overlaps(rda, logs, *k.split("-")) if "-" in k else half(logs, k)


def collect(parts, reference):
    if set(parts) != set(PARTS):
        raise ValueError("missing checks")
    for k, row in parts.items():
        if "-" in k:
            for which in ("matched", "opposite"):
                v = row[which]
                if v != sorted(v) or max(v) > min(
                    row["marker_count"], row["table_count"]
                ):
                    raise ValueError("inconsistent matches")
            if (
                k.startswith("onset")
                and row["marker_count"] != reference["match"]["valid_first"]
            ):
                raise ValueError("changed denominator")
    if (
        parts["early"]["hits"] + parts["late"]["hits"]
        != reference["first"]["scores"]["both"]["hits"]
    ):
        raise ValueError("split does not recover all trials")
    return dict(windows_ms=WINDOWS, **parts)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    record = json.loads((data.HERE / "results.json").read_text())
    print(
        json.dumps(
            collect({k: part(k, root, root) for k in PARTS}, record),
            indent=2,
            sort_keys=True,
        )
    )
