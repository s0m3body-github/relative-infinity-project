"""Enumerate all aligned 2- and 3-register gates and one 4-register class."""
from itertools import product
from ..batch import submit,tests
from .ports import channels,table,essential,monotone,tap,aligned

PARTS = [str(i) for i in range(32)]


def identity(n,start,stride):
    size = 1<<n
    target = channels(tuple(range(size)))
    totals = dict(total=0,monotone=0,reversible=0,complete=0,both=0)
    for k in range(start,1<<(size-2),stride):
        f = table(n,k)
        if channels(f)!=target:
            raise ArithmeticError("changed ordinary law")
        full = essential(f)==(size-1,)*n
        perm = len(set(f))==size
        totals["total"] += 1
        totals["monotone"] += monotone(f)
        totals["reversible"] += perm
        totals["complete"] += full
        totals["both"] += full and perm
    return totals


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.lag.test_ports",
                     "foundations.agency.shared.test_arms")
    # Canonical representative has the top bit clear on every mixed input.
    count = 0
    for j in range(int(k),4**6,32):
        base = (0,*(j >> (2*i) & 3 for i in range(6)),7)
        target = channels(base)
        skew = set()
        for h in range(64):
            gate = table(3,h,base)
            if channels(gate)!=target:
                raise ArithmeticError("nonidentical members")
            skew.add(channels(gate,1,3))
        if len(skew)!=64:
            raise ArithmeticError("skew did not separate the class")
        count += 1
    return dict(flags=[],classes=count,identity=identity(4,int(k),32))


def review(rows):
    two = aligned()
    counts = [len(set(fn(f) for f in two)) for fn in
              (channels,lambda f:channels(f,1,3),tap)]
    result = {str(n):identity(n,0,1) for n in (2,3)}
    result["4"] = {key:sum(rows[k]["identity"][key] for k in PARTS)
                   for key in result["2"]}
    three = sum(rows[k]["classes"] for k in PARTS)
    flags = []
    if counts!=[4,16,16] or three!=4096:
        flags.append("quotient")
    for n in (2,3,4):
        r = result[str(n)]
        if (r["reversible"]!=1<<((1<<(n-1))-1) or
            r["monotone"]!=(4 if n==2 else 1)):
            flags.append("admissibility "+str(n))
    return dict(flags=flags,tests=rows["tests"]["tests"],two=counts,
                three_classes=three,three_laws=three*64,identity=result)


if __name__=="__main__":
    submit("lagports",PARTS,["lag/"+s for s in ("__init__.py","protocol.md",
           "ports.py","test_ports.py")]+["arms.py","test_arms.py"],evaluate,review)
