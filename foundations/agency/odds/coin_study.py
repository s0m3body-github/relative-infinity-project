"""Separate order, supplied fair bits and the silent history."""
from fractions import Fraction as F
from .batch import plain, submit, tests
from .coins import solve, residue


PARTS = sorted({f"g{n:02}0" for n in range(1,21)} |
               {f"m{n:02}{i}" for n in (1,2,3) for i in range(3)} |
               {f"{arm}01{i}" for arm in "mg" for i in range(9)} | {"m023","m024"})


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.odds.test_coins")
    loss,n,bits = k[0]=="m",int(k[1:3]),int(k[3])
    flags = []
    counts = solve(n,loss,bits,False)
    result = dict(flags=flags,counts=counts)
    if n <= 8:
        ordered = solve(n,loss,bits,True)
        result["ordered"] = ordered
        if counts and (not ordered or ordered["d"] < counts["d"]):
            flags.append("order")
    if loss:
        result["silent_counts"] = residue(n,bits)
        if bits < 2 and result["ordered"]:
            flags.append("silent")
    return plain(result)


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {a:{k:rows[k][a]["d"] for k in PARTS if rows[k].get(a) and F(rows[k][a]["d"])>0}
              for a in ("counts","ordered")}
    return dict(flags=flags,tests=rows["tests"]["tests"],strict=report)


if __name__ == "__main__":
    submit("oddscoin",PARTS,["safe-plan.md","coin-plan.md","coins.py","test_coins.py"],
           evaluate,review)
