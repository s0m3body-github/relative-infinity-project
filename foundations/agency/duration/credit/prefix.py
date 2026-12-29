"""Use first presentations only, including a conservative stop for missing trials."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import dist

from ..sequence import data, trials


@dataclass(frozen=True)
class Block:
    rows: tuple
    # full, gap after prefix, or whole run charged at the worst possible value
    status: str


SIZES = {"events": 23, "exp1": 22, "exp2": 14}


def before_gap(indices):
    if not indices or min(indices) < 1:
        raise ValueError("invalid trial indices")
    count = 0
    for number, index in enumerate(sorted(indices), 1):
        if number != index:
            return count, True
        count += indices[index] == 3
    return count, False


def nominal():
    return {
        (i, p): tuple(trials.TOTALS[i] * (k + 2) / 9 for k in p)
        for i, p in sorted(trials.KEYS)
    }


def recorded(logs):
    people, audit = trials.recover(logs)
    blocks = [
        [Block(tuple(rows), "full" if rows else "lost") for rows in person]
        for person in people
    ]
    if sum(audit["unscored_runs"].values()) != 5 or audit["slots"]["ok"] != 3120:
        raise ValueError("different marker reconstruction")
    return blocks, nominal()


def behavior(rda, name):
    # Reconstruct the trial index sequence from every condition. Independently
    # match each retained triplet to the earlier table by all three responses.
    c = data.read(rda, name)
    ids = defaultdict(lambda: defaultdict(dict))
    for j, s in enumerate(c["subj"]):
        b, t, n, p = [
            data.number(c[k][j]) for k in ("block", "trial", "n_item", "position")
        ]
        row = ids[s, b][t]
        if p in row:
            raise ValueError("duplicated trial position")
        row[p] = (n, c["itemDur"][j], c["estim"][j])
    people, _ = trials.table(rda, name)
    subjects = sorted(set(s for s, b in ids))
    expected = SIZES[name] - int(name == "exp1")
    if len(subjects) != expected or len(ids) != expected * 6:
        raise ValueError("changed cohort size")
    templates = {}
    blocks = []
    for s, person in zip(subjects, people, strict=True):
        group = []
        for b, rows in zip(range(1, 7), person, strict=True):
            block = ids[s, b]
            lengths = {}
            for t, items in sorted(block.items()):
                n = len(items)
                if set(items) != set(range(1, n + 1)) or any(
                    a != n for a, x, y in items.values()
                ):
                    raise ValueError("incorrect item indices")
                lengths[t] = n
            if Counter(lengths.values()) != {1: 18, 2: 18, 3: 18}:
                raise ValueError("need a complete 54-trial export")
            for row, t in zip(
                rows, [t for t in lengths if lengths[t] == 3], strict=True
            ):
                x, y = [tuple(block[t][p][k] for p in (1, 2, 3)) for k in (1, 2)]
                if (
                    row.x != x
                    or row.y != y
                    or dist(x, templates.setdefault(row.key, x)) > 1e-10
                ):
                    raise ValueError("different order, template or response")
            keep, gap = before_gap(lengths)
            group.append(Block(tuple(rows[:keep]), "gap" if gap else "full"))
        blocks.append(group)
    if set(templates) != trials.KEYS:
        raise ValueError("unavailable profiles")
    return blocks, templates


def cohort(name, rda, logs):
    return recorded(logs) if name == "events" else behavior(rda, name)


def audit(name, rda, logs):
    people, templates = cohort(name, rda, logs)
    blocks = [b for p in people for b in p]
    return dict(
        recruited=SIZES[name],
        available=len(people),
        blocks=len(blocks),
        status=dict(Counter(b.status for b in blocks)),
        retained=sum(len(b.rows) for b in blocks),
        valid=sum(bool(row.y) for b in blocks for row in b.rows),
        charged_gaps=sum(b.status == "gap" and len(b.rows) < 18 for b in blocks),
        unused=sum(18 - len(b.rows) for b in blocks),
        unique_profiles=len(set(templates.values())),
    )
