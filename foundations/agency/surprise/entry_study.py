"""Release the assumption that everyone buys a diagnostic before delivery."""
from fractions import Fraction as F
from itertools import product
from .batch import submit,tests
from .offer import clock,options

RATES = (0,8,12,14,16)
OWN = (F(0),F(1,2),F(3,4),F(7,8),F(112,113),F(127,128),F(1))
GRID = list(product(RATES,OWN))
PARTS = ["clock"]+[f"e{i}" for i in range(len(GRID))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_offer")
    if k=="clock":
        return clock()
    q,s = GRID[int(k[1:])]
    kept,flags = [],[]
    cases = 0
    controls = (F(0),F(1,2),F(7,8),F(1))
    copies = (F(0),F(75,196),F(83,196),F(13,28),F(47,49),F(48,49),F(97,98),F(1))
    for r,t,b in product(controls,controls,copies):
        cases += 1
        z = options(q,r,b,s,t)
        expected = dict(own=s*(1+r*q/16)/4,send=t*(1+b*r*q/16)/4,
                        skip_own=s*F(7,16),skip_send=t*F(7,16))
        if any(z[n]!=v for n,v in expected.items()):
            flags.append(["entry",cases])
        if q==14 and s==F(3,4) and r==F(7,8) and t==1:
            if max(z.values())!=max(expected.values()):
                flags.append(["flag",cases])
            kept.append(dict(b=str(b),score={name:str(value) for name,value in z.items()}))
    return dict(flags=flags,q=q,s=str(s),cases=cases,examples=kept)


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                clock=rows["clock"],trials=sum(rows[k]["cases"] for k in PARTS[1:]),
                released=[r for k in PARTS[1:] for r in rows[k]["examples"]])


if __name__=="__main__":
    submit("entry",PARTS,["acquisition-plan.md","offer.py","test_offer.py",
           "../lifetime/cell.py","../lifetime/mark.py","../lifetime/planner.py"],evaluate,review)
