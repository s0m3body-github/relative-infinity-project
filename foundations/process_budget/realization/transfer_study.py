"""Retain every failed transfer. Recheck all successful constructions in the reduction."""
from . import transfer as t
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from itertools import product

PARTS = (["tests","fixed-1","fixed-2"]+
         [f"{k}-{r}" for k,r in product(("fine","band"),(1,2))]+
         [f"{k}-{r}-{a}" for k,r,a in product(("40","40b","refit"),(1,2),(0,2))])
FILES = [*(t.c.HERE/f for f in ("certificate.py","counting.py","transfer.py",
              "transfer-protocol.md","test_transfer.py","propagation.json","measurements.json")),
         t.PRIOR,*sorted((t.c.HERE/"input").glob("hp*")),
         "rip_queue/recipes/phase-transfer-run.json","rip_queue/recipes/phase-transfer-score.json",
         "rip_queue/studies/phase-transfer.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_transfer")
    key,r,*other = part.split("-")
    if key=="fixed":
        return t.fixed(int(r))
    if not other:
        return t.propose(key,int(r))
    if key=="refit":
        return t.recalibrate(int(r),-int(other[0]))
    return t.old_count(key,int(r),-int(other[0]))


def review(data):
    flags,proofs = [],{}
    for k,row in data.items():
        if k.startswith(("fine-","band-")) and not row["flags"]:
            proof = t.validate(row["which"],row["sides"],row["raw"])
            if proof["flags"]:
                flags.append(k)
            proofs[k] = min(r["buffer"] for r in proof["records"].values())
        if k.startswith("refit-"):
            y = t.tables("fine")["90"]
            n,r,a = row["n"],row["sides"],row["angle"]
            proofs[k] = [n,t.count.primal(y,r,a,n,row["kernel"]),
                         t.count.separate(y,r,a,n-1,row["dual"])]
    return dict(flags=flags,proofs=proofs,tests=data["tests"]["tests"])


if __name__=="__main__":
    run("phase-transfer",PARTS,FILES,evaluate,review)
