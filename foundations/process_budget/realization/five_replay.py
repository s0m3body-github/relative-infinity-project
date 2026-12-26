"""Replay stored witnesses, including a second positivity check via leading minors."""
from flint import acb_mat, arb
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import five as f

PARTS = ["tests","pivots","minors-1","minors-2"]
FILES = [*(f.c.HERE/p for p in ("five-protocol.md","test_five.py","test_transfer.py","five.py",
       "five_study.py","five.json","propagation.json","certificate.py","counting.py","transfer.py")),
       "rip_queue/recipes/phase-proof-run.json","rip_queue/recipes/phase-proof-score.json",
       "rip_queue/studies/phase-proof.json"]


def positive(block):
    for k in range(1,6):
        d = acb_mat([a[:k] for a in block[:k]]).det()
        if not (d.imag.contains(0) and d.real>0):
            raise ArithmeticError("Leading minor")


def minors(mode,r,x):
    n = x["n"]
    g = f.gram(n)
    patterns = [[int(abs(p-q)<12) for q in (24,36,48,60)] for p in (18,30,42,54,66)]
    a = [f.unpack(v) for v in x["raw"]]
    for b in a:
        positive(b)
    positive([[g[i][j]-sum(b[i][j] for b in a) for j in f.I] for i in f.I])
    readings = [sum(b[i][i].real*w[j] for b,w in zip(a,patterns))/r for i in f.I for j in range(4)]
    tables = f.targets(mode)
    errors = [abs(u-v) for row in tables for u,v in zip(row,readings,strict=True)]
    if not all(e<arb(".01") for e in errors):
        raise ArithmeticError("Target")
    h = f.unpack(x["h"],1)
    positive(h)
    for w in patterns:
        b = [v.copy() for v in h]
        for i in f.I:
            b[i][i] -= arb(sum(x["d"][4*i+j]*w[j] for j in range(4)))/r
        positive(b)
    product = acb_mat(f.gram(n-1))*acb_mat(h)
    price = sum(product[i,i] for i in f.I)
    demanded = sum(max((d*v).lower() for v in col) for d,col in zip(x["d"],zip(*tables),strict=True))
    bound = (demanded-price.real)/sum(map(abs,x["d"]))
    if not (price.imag.contains(0) and bound>arb(".01")):
        raise ArithmeticError("Dual")
    return [n,max(map(float,errors)),float(bound)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_five",__package__+".test_transfer")
    if part=="pivots":
        return dict(proofs=f.verify(),labels=f.labels("both"),flags=[])
    r = int(part[-1])
    return dict(proofs={k:minors(k.split("-")[0],r,v) for k,v in f.archive().items()
                        if k.endswith(part[-2:])},flags=[])


def review(rows):
    a = rows["pivots"]["proofs"]
    b = {**rows["minors-1"]["proofs"],**rows["minors-2"]["proofs"]}
    if len(a)!=6 or set(a)!=set(b):
        raise ValueError("Missing certificates")
    return dict(proofs=a,labels=rows["pivots"]["labels"],tests=rows["tests"]["tests"],
                flags=[k for k in a if max(abs(x-y) for x,y in zip(a[k],b[k],strict=True))>1e-12])


if __name__=="__main__":
    run("phase-proof",PARTS,FILES,evaluate,review)
