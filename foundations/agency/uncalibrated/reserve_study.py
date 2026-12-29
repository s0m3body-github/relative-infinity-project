"""Try two real contacts at all tested delays and even initial energy reserves."""
from fractions import Fraction as F
from .batch import plain,submit,tests
from .reserve import survey

PARTS = [str(x)+str(d) for x in (2,4,6,8) for d in range(1,9)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_reserve","foundations.agency.uncalibrated.test_price")
    x,d = map(int,k)
    return plain(dict(flags=[],data={m:[survey((x,m),d,g) for g in (True,False)] for m in range(1,9)}))


def review(rows):
    results = {}
    for i,name in enumerate(("even","any")):
        w = {(k[0]+m,k[1]):row[i] for k in PARTS for m,row in rows[k]["data"].items() if row[i]["wins"]}
        if not w:
            results[name] = {}
            continue
        top = max(w,key=lambda k:F(w[k]["peak"]["net"]))
        results[name] = dict(cells=len(w),starts=len({k[0] for k in w}),
                            delays=sorted({k[1] for k in w}),key=top,top=w[top],
                            earliest=min((r["first"]+int(k[1])+1,*k) for k,r in w.items()),
                            reversals=sum(len(r["changes"])>1 for r in w.values()))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],**results))


if __name__=="__main__":
    submit("lawreserve",PARTS,["reserve.py","price.py","body.py","test_reserve.py","test_price.py",
                             "reserve-plan.md","price-plan.md","lawprice.json"],evaluate,review)
