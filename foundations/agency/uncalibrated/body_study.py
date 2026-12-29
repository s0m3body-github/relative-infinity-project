"""Retain every paid and powered schedule. Late evidence has a fixed time and price."""
from fractions import Fraction as F
from itertools import product
from .batch import plain,submit,tests
from .body import STARTS,pilot_value,events,menu

PARTS = [str(x)+str(y) for x,y in STARTS]
PATTERNS = ["".join(w) for w in product("-I",repeat=3)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_body","foundations.agency.uncalibrated.test_channel")
    z = tuple(map(int,k))
    baseline = pilot_value(z,"---",1)
    free = pilot_value(z,"III",0)
    rows = {w:pilot_value(z,w,1) for w in PATTERNS}
    for w,row in rows.items():
        if not (row["intact"]<=free["intact"]<=baseline["known"] and
                row["erased"]<=baseline["intact"] and row["adjacent"]==row["erased"] and
                row["delayed"]<=row["intact"]):
            raise ArithmeticError("access or survival")
    return plain(dict(flags=[],rows=rows,free=free,
                      crossing=[(i,x,y) for i,(_,_,(x,y)) in enumerate(events(z)) if x*y<0],
                      reachable=menu(z)[2]))


def review(rows):
    out = dict(flags=[],tests=rows["tests"]["tests"])
    for w in ["free","I-I","III","best"]:
        def assess(k):
            allrows = rows[k]["rows"]
            row = (rows[k]["free"] if w=="free" else
                   max(allrows.values(),key=lambda z:F(z["intact"])) if w=="best" else allrows[w])
            wait = F(allrows["---"]["intact"])
            return dict(net=F(row["intact"])-wait,read=F(row["intact"])-F(row["erased"]),
                        donor=F(row["intact"])-F(row["donor"]),loss=F(row["intact"])-F(row["delayed"]))
        scores = {k:assess(k) for k in PARTS}
        def summary(field):
            key = max(PARTS,key=lambda i:scores[i][field])
            return [sum(r[field]>0 for r in scores.values()),key,scores[key][field]]
        out[w] = {field:summary(field) for field in ("net","read","donor","loss")}
    out["crossings"] = {k:rows[k]["crossing"] for k in PARTS if rows[k]["crossing"]}
    return plain(out)


if __name__=="__main__":
    submit("lawbody",PARTS,["body.py","test_body.py","test_channel.py","lawpair.json"],evaluate,review)
