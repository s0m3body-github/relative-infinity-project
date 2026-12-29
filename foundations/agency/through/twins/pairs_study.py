"""Compare every mixture of eight classical tables with the coupling argument."""
from math import comb
from .batch import submit,tests
from .pairs import census,programs

PARTS = [str(n) for n in range(81)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_pairs")
    a,b = divmod(int(k),9)
    row = census(8,a,b)
    row["three"] = programs(a,b)
    row["flags"].extend(row["three"]["flags"])
    return row


def review(rows):
    v = [rows[k] for k in PARTS]
    totals = {key:sum(r[key] for r in v) for key in ("tables","records","unique","narrower")}
    return dict(flags=[] if totals["tables"]==comb(23,15) else ["count"],
                tests=rows["tests"]["tests"],balanced=rows["40"],
                residual=max(r["three"]["residual"] for r in v),**totals)


if __name__=="__main__":
    submit("twinpairs",PARTS,["pairs.py","test_pairs.py","forecast.md"],evaluate,review)
