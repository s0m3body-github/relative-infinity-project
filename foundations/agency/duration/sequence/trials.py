"""Build ordered blocks of trials. Only the analyst sees labels and feedback."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import permutations
from math import isfinite

from . import data, events

TOTALS = (1.6, 2.4, 3.6)
# Mode of the first two duration markers within each numbered retention code.
ORDERS = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
KEYS = {(i, p) for i in range(3) for p in permutations(range(3))}
EVENT_HASH = "22a21f5e7f6ef792a1bec96923f25f63e6d0cf48fbbd67437bc2886cea32e2cb"


@dataclass(frozen=True)
class Trial:
    key: tuple
    x: tuple
    y: tuple
    reason: str
    trimmed: bool = False


def event(trial):
    labels = [(k, s) for k, s in trial if k.startswith("rp_on/3_item/")]
    if len(labels) != 1:
        return None
    label, retention = labels[0]
    _, _, total, code = label.split("/")
    i = ("short", "medium", "long").index(total)
    order = ORDERS[int(code) - 1]
    x = tuple(TOTALS[i] * (k + 2) / 9 for k in order)

    def row(reason, y=()):
        return Trial((i, order), x, y, reason)

    stim = [(k, s) for k, s in trial if k.startswith("stim/")]
    if [k for k, s in stim] != ["stim/1", "stim/2", "stim/3", "stim/4"]:
        return row("stimulus")
    t = [s for k, s in stim][1:] + [retention - 500]
    if any(abs(b - a - z * 1000) > 10 for z, a, b in zip(x, t, t[1:])):
        return row("stimulus")
    if any(k == "missing_response" for k, s in trial):
        return row("missing")
    presses = [(k, s) for k, s in trial if k.startswith("response/onset")]
    feedback = [s for k, s in trial if k == "feedback"]
    if [k for k, s in presses] != [f"response/onset/{n}" for n in range(1, 5)] or len(
        feedback
    ) != 1:
        return row("response")
    p = [s for k, s in presses]
    if p[0] - retention < 4200:
        return row("early")
    if any(a >= b for a, b in zip(p, p[1:] + feedback)):
        return row("response")
    return row("ok", tuple((b - a) / 1000 for a, b in zip(p, p[1:])))


def choose(rows, last=False):
    """Fail closed on an incomplete or ambiguous block, even in sensitivity runs."""
    if None in rows or {r.key for r in rows} != KEYS:
        return []
    chosen = {}
    for ix, r in enumerate(rows):
        if last or r.key not in chosen:
            chosen[r.key] = ix
    return [rows[ix] for ix in sorted(chosen.values())]


def opportunities(rows):
    pairs, orders = set(), set()
    for r in rows:
        i, p = r.key
        yield (i, p[2]) not in pairs, True, p not in orders
        pairs.add((i, p[2]))
        orders.add(p)


def recover(root, last=False):
    digest, runs = events.markers(root)
    if digest != EVENT_HASH:
        raise ValueError("event manifest mismatch")
    people = defaultdict(list)
    failures, retained, schedules = Counter(), Counter(), Counter()
    recurrence = Counter()
    for (subject, b), run in sorted(runs.items()):
        attempts = []
        prior = {}
        for trial in run:
            if not any(
                k.startswith("rp_on/3_item/") or k in ("stim/3", "stim/4")
                for k, s in trial
            ):
                continue
            r = event(trial)
            attempts.append(r)
            if r is not None:
                if r.key in prior:
                    recurrence[prior[r.key]] += 1
                prior[r.key] = r.reason
        batch = choose(attempts, last)
        people[subject].append(batch)
        if not batch:
            failures["ambiguous" if None in attempts else "incomplete"] += 1
        else:
            schedules[tuple(r.key for r in batch)] += 1
            retained.update(r.reason for r in batch)
    if len(people) != 23 or any(len(v) != 8 for v in people.values()):
        raise ValueError("unexpected run count")
    return list(people.values()), dict(
        unscored_runs=dict(failures),
        slots=dict(retained),
        repeated_orders=sum(n - 1 for n in schedules.values()),
        repeats_after=dict(recurrence),
    )


def table(root, name):
    """Rank the archived physical targets and order by trial index, never file order."""
    c = data.read(root, name)
    by_trial = defaultdict(list)
    for i, subject in enumerate(c["subj"]):
        if data.number(c["n_item"][i]) == 3:
            by_trial[
                subject, data.number(c["block"][i]), data.number(c["trial"][i])
            ].append(i)
    totals = tuple(sorted(set(c["seqDur"][ids[0]] for ids in by_trial.values())))
    if len(totals) != 3:
        raise ValueError("unexpected scale levels")
    groups = defaultdict(list)
    for (s, b, t), ids in sorted(by_trial.items()):
        ids.sort(key=c["position"].__getitem__)
        if [c["position"][j] for j in ids] != [1, 2, 3]:
            raise ValueError("missing item")
        x, y = [tuple(c[k][j] for j in ids) for k in ("itemDur", "estim")]
        total = c["seqDur"][ids[0]]
        if abs(sum(x) - total) > 0.000051 or len(set(x)) != 3:
            raise ValueError("ambiguous target")
        key = totals.index(total), tuple(sorted(x).index(z) for z in x)
        trim = any(not -3 < c["estimNorm_z"][j] < 3 for j in ids)
        valid = all(isfinite(z) and z > 0 for z in y)
        groups[s, b].append(
            Trial(key, x, y if valid else (), "ok" if valid else "response", trim)
        )
    people = defaultdict(list)
    for (s, b), rows in groups.items():
        if len(rows) != 18 or not choose(rows):
            raise ValueError("incomplete order set in table")
        people[s].append(rows)
    return list(people.values()), totals
