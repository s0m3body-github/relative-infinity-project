"""The return's price in one irreversible history. No conditioning on survival."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .bridge import STATION, lifetime
from .use import SETTINGS, PARTS


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_bridge",
                     "foundations.agency.receipts.test_use")
    a = tuple(map(int, k))
    counts, examples, flags = {}, {}, []
    for fee in (1, 3):
        for args in SETTINGS:
            h, p, copy, trusted, w = args
            tag = str(fee)+("_direct" if trusted else "_echo")
            totals = counts.setdefault(tag, dict(cases=0, funded=0, erased_gain=0, better=0,
                                                 loses=0, free_debit=0, higher=0, lower=0))
            z = lifetime(a, *args, fee)
            totals["cases"] += 1
            totals["funded"] += z["funded"]
            if z["early_death"] + z["silent"] + z["received"] != 1:
                flags.append("missing mass")
            if z["learn"][0] > z["matched"]:
                totals["erased_gain"] += 1
                totals["free_debit"] += int(z["matched"] == z["skip"][0])
                totals["loses"] += int(z["learn"][0] < z["skip"][0])
                examples[(fee, *args)] = z
                if w in (0, 1):
                    flags.append("known")
            if z["learn"][0] > z["skip"][0]:
                totals["better"] += 1
                totals["higher"] += int(z["learn"][1] > z["skip"][1])
                totals["lower"] += int(z["learn"][1] < z["skip"][1])
    return plain(dict(flags=flags, counts=counts, examples=examples))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {key: {col: sum(rows[k]["counts"][key][col] for k in PARTS) for col in fields}
              for key, fields in rows["54"]["counts"].items()}
    top = {}
    for k in PARTS:
        for key, example in rows[k]["examples"].items():
            group = key[1]+"_"+("direct" if ", True, Fraction" in key else "echo")
            if group not in top or F(example["improvement"]) > F(top[group][-1]):
                top[group] = [k, key, example["improvement"]]
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report,
                station=str(STATION), top=top)


if __name__ == "__main__":
    submit("receiptbody", PARTS, ["use-plan.md", "bridge.py", "test_bridge.py", "use.py",
           "test_use.py", "receiptuse.json"], evaluate, review)
