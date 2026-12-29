"""All priors, at both prices and all settings, with a regime oracle as a ceiling."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .price import certificate
from .use import PARTS, BASE


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_price",
                     "foundations.agency.receipts.test_bridge")
    a = tuple(map(int, k))
    counts, records, flags = {}, {}, []
    for fee in (1, 3):
        for h, p, copy, trusted in BASE:
            group = str(fee)+("_direct" if trusted else "_echo")
            totals = counts.setdefault(group, dict(cases=0, funded=0, oracle=0, paid=0,
                                                    loss_at_peak=0, gain_at_peak=0, overlap=0,
                                                    extra_cost_at_peak=0, off_grid=0))
            totals["cases"] += 1
            totals["funded"] += int(a[0] > fee)
            z = certificate(a, h, p, copy, trusted, fee)
            if z["oracle"][1] > 0:
                totals["oracle"] += 1
                records[fee,h,p,copy,trusted] = z
            if z["wins"]:
                totals["paid"] += 1
                peak = z["at_peak"]
                x, y = peak["skip"], peak["learn"]
                if z["oracle"][1] < z["peak"][1] or y[0] <= x[0]:
                    flags.append("oracle")
                totals["extra_cost_at_peak"] += int(peak["matched"][0] < x[0])
                totals["off_grid"] += int(not any(lo < F(i,8) < hi
                                           for lo,hi in z["wins"] for i in range(9)))
                label = ("gain_at_peak" if y[1] > x[2] else
                         "loss_at_peak" if y[2] < x[1] else "overlap")
                totals[label] += 1
    return plain(dict(flags=flags, counts=counts, records=records))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {key: {col: sum(rows[k]["counts"][key][col] for k in PARTS) for col in fields}
              for key, fields in rows["54"]["counts"].items()}
    top = {}
    for k in PARTS:
        for key, z in rows[k]["records"].items():
            group = key[1]+"_"+("direct" if key.endswith("True)") else "echo")
            if group not in top or F(z["peak"][1]) > F(top[group][-1]):
                top[group] = [k, key, z["peak"][0], z["peak"][1]]
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report, top=top)


if __name__ == "__main__":
    submit("receiptprice", PARTS, ["use-plan.md", "price-plan.md", "bridge.py",
           "test_bridge.py", "use.py", "test_price.py", "price.py", "receiptbody.json"],
           evaluate, review)
