"""Exhaust delayed binary gates and average over stable hidden output signs."""
from collections import Counter
from itertools import product

from .batch import submit, tests
from .cut import changes, missing_contrast, record, roles, run, settings

D = (1, 2, 3, 5, 8, 13, 21, 34)
PARTS = list(map(str, range(len(D))))


def evaluate(part):
    if part == "tests":
        return tests(__package__ + ".test_cut")
    d = D[int(part)]
    counts, checks, bad = Counter(), 0, []
    for remote, gate, x in product(range(4), range(16), range(2)):
        # Compare actual arrival records with direct truth-table indexing.
        abc = record(x, remote, gate, d)
        for (i, j), value in zip(settings(x), abc):
            direct = (gate >> (2*i + ((remote >> j) & 1))) & 1
            if run(i, j, remote, gate, d) != [0]*(2*d) + [direct] or value != direct:
                bad.append("wire")
            checks += 1
        a, b, c = abc
        predicted = roles(*changes(*abc))
        actual = (int(a != b == c), int(a == c != b), int(a == b != c))
        if predicted != actual or (remote in (0, 3) and any(actual[:2])):
            bad.append("role")
        counts[("use", "cancel", "local", "none")[(actual + (1,)).index(1)]] += 1

    # Condition on every public command. A common fair output mask defeats
    # every single-command read even when the response roles differ.
    examples = {}
    for name, gate, turns in (("use", 10, [2]), ("cancel", 6, [2]),
                               ("local", 12, [2]), ("unused", 0, [2]),
                               ("replay", 10, [0, 3])):
        bag = [record(x, remote, gate ^ (15*mask), d)
               for mask, x, remote in product(range(2), range(2), turns)]
        sums = tuple(map(sum, zip(*(changes(*r) for r in bag))))
        examples[name] = dict(total=len(bag), changes=sums, roles=roles(*sums))
        for i, j in product(range(2), repeat=2):
            outcomes = [run(i, j, remote, gate ^ (15*m), d)[-1]
                        for m, remote in product(range(2), turns)]
            if 2*sum(outcomes) != len(outcomes):
                bad.append("single")
    return dict(flags=bad, ticks=2*d, checks=checks, counts=dict(counts), examples=examples)


def review(rows):
    arms = [rows[k] for k in PARTS]
    base = arms[0]
    errors = []
    if any(row["counts"] != base["counts"] or row["examples"] != base["examples"]
           for row in arms):
        errors.append("delay")
    holes = {str(k): witness for k, witness in missing_contrast()}
    if len(holes) != 3:
        errors.append("minimality")
    return dict(flags=errors, tests=rows["tests"]["tests"], counts_per_delay=base["counts"],
                contacts=sum(r["checks"] for r in arms), ticks=[r["ticks"] for r in arms],
                examples=base["examples"], missing=holes)


if __name__ == "__main__":
    submit("cut", PARTS, ["cut.py", "test_cut.py"], evaluate, review)
