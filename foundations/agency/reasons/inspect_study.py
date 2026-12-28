"""One decision from two separate calibration records."""
from statistics import mean
from .batch import submit,tests
from .reserves import SIZES, REPEATS
from .inspect_cell import trial

PARTS = [f"i{i}" for i in range(len(SIZES)*REPEATS)]


def evaluate(k):
    if k == "tests":
        return tests(*[__package__+".test_"+t for t in
                       ("price","policy","dependence","reserves","inspect")])
    i = int(k[1:])
    return trial(SIZES[i//REPEATS],i)


def summarize(rows):
    results = []
    for group in zip(*(r["conditions"] for r in rows)):
        record = dict(state=group[0]["state"], reference=group[0]["reference"],
                      buys=sum(x["rule"]["buy"] for x in group),
                      donor_buys=sum(x["donor_buy"] for x in group),
                      best=sum(x["score"] == x["reference"]["best"] for x in group))
        for metric in ("score","donor_held","borrowed","donor_trained","reversed"):
            record[metric] = mean(x[metric] for x in group)
        results.append(record)
    return results


def review(rows):
    groups = {str(n):summarize([rows[k] for k in PARTS if rows[k]["n"] == n]) for n in SIZES}
    flags = [k for k,r in rows.items() if r["flags"]]
    for r, buy in zip(groups[str(SIZES[-1])], (False,True,True,False)):
        if (r["buys"] if buy else REPEATS-r["buys"]) <= REPEATS//2:
            flags.append(r["state"])
    return dict(flags=flags, tests=rows["tests"]["tests"],groups=groups,
                cells=sum(rows[k]["cells"] for k in PARTS))


if __name__ == "__main__":
    submit("agency-inspect",PARTS,["reserve-plan.md","inspect_cell.py","test_inspect.py",
           "reserves.py","test_reserves.py","price.py","test_price.py","dependence.py",
           "test_dependence.py","policy.py","test_policy.py","../deliberation/learner.py"],
           evaluate,review)
