"""Check both lower bounds on every deterministic two-party program."""

from collections import Counter
from itertools import product
from .packet import submit, tests
from .pair import INPUTS, table, replay, exhaustive, summarize

PARTS = ["".join(w) for w in product("01", repeat=4)]


def evaluate(k):
    if k == "tests":
        return tests("foundations.present.answers.test_pair")
    counts = exhaustive(tuple(map(int, k)))
    return dict(
        flags=[],
        histogram={"".join(map(str, row)): n for row, n in sorted(counts.items())},
    )


def review(rows):
    hist = Counter()
    for k in PARTS:
        hist.update(
            {tuple(map(int, key)): n for key, n in rows[k]["histogram"].items()}
        )
    totals = summarize(hist)
    checks = 0
    for i, y in INPUTS:
        local = Counter()
        for fault in INPUTS:
            a, b = Counter(), Counter()
            for coin in (0, 1):
                u, v = table(fault, coin)
                local[u[i], v[y]] += 1
                r, s = replay(u, v, i, y)
                a[r] += 1
                b[s] += 1
                if (r != s) != (fault == (i, y)):
                    raise ArithmeticError("wrong fault")
            if a != b or a != Counter({(0, i * y): 1, (1, 1 ^ (i * y)): 1}):
                raise ArithmeticError("repaired law")
            checks += 1
        if any(local[x, z] != (3 if x ^ z == i * y else 1) for x, z in INPUTS):
            raise ArithmeticError("local boundary")
    expected = dict(
        programs=4096,
        insensitive=16,
        perfectBoth=16,
        perfectByChangedSettings={"1": 8, "3": 8},
    )
    return dict(
        flags=[] if totals == expected and checks == 16 else ["enumeration"],
        tests=rows["tests"]["tests"],
        repairedDistributions=checks,
        **totals
    )


if __name__ == "__main__":
    submit("bellorder", PARTS, ["pair.py", "test_pair.py"], evaluate, review)
