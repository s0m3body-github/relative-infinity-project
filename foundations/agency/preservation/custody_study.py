"""Two carriers facing independent passive supplies. Count the same births in both arms."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .custody import plan, HALF
from .reserves import BENEFIT, ADMIT

PARTS = [s+str(e)+str(m) for s in ("m", "f") for e in range(1, 9) for m in range(1, 9)]
SETTINGS = [(h, HALF) for h in range(1, 7)]+[(3, F(i, 8)) for i in range(9) if i != 4]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.preservation.test_custody")
    a = tuple(map(int, k[1:]))
    b = a if k[0] == "m" else (8, 8)
    flags = []
    result = {}
    for h, p in SETTINGS:
        key = str(h)+"_"+str(p)
        base, copy = (plan(a, b, h, p, flag) for flag in (False, True))
        if base["strength"] > copy["strength"] or max(base["erased"], copy["erased"]) != HALF:
            flags.append(key)
        result[key] = [base, copy]
    return plain(dict(flags=flags, a=a, b=b, result=result))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for j in (0, 1):
        cases = [(k, tag, pair[j]) for k in PARTS for tag, pair in rows[k]["result"].items()]
        buys = [(k, t, z) for k, t, z in cases if F(z["strength"]) > F(z["skip"])]
        switches = [(k,t,z) for k,t,z in buys if F(z["routes"]["keep"]) and
                    (F(z["routes"]["send"]) or F(z["routes"]["copy"]))]
        loss = [(k,t,z) for k,t,z in switches if F(z["live"]) < F(z["original"])]
        def summarize(seq):
            if not seq:
                return None
            k,t,z = max(seq, key=lambda x: F(x[2]["strength"])-F(x[2]["skip"]))
            price = BENEFIT*(F(z["strength"])-F(z["skip"]))
            return dict(row=k, point=t, lift=float(price), population=float(ADMIT**2*price))
        report[j] = dict(cases=len(cases), buy=len(buys), switch=len(switches),
                         lost_survival=len(loss), best=summarize(buys), example=summarize(loss),
                         early=sum(F(z["strength"]) > F(z["fixed"]) for _,_,z in buys),
                         hurt=sum(F(z["broken"]) < F(z["skip"]) for _,_,z in buys))
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report)


if __name__ == "__main__":
    submit("keepcustody", PARTS, ["keepsign.json", "body-plan.md", "custody-plan.md",
           "reserves.py", "custody.py", "test_custody.py", "../lifetime/planner.py"], evaluate, review)
