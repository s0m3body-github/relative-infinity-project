"""Independent optimal receiver tasks. No 120-point data allowed here."""
from . import fit
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = fit.HERE
PARTS = ["tests","joint-1","joint-2","count-1-0","count-1-16","count-2-0","count-2-16"]
FILES = [*(D/t for t in ("extension.md","design.json","test_fit.py","fit.py")),
         *(D.parent/t for t in ("propagation.json","certificate.py","counting.py")),
         "rip_queue/recipes/pointer-limit-run.json","rip_queue/recipes/pointer-limit-score.json",
         "rip_queue/studies/pointer-limit.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_fit")
    kind,r,*a = part.split("-")
    return fit.search(int(r),"collective" if kind=="joint" else "count",-int(a[0]) if a else 0)


def review(rows):
    checked = {}
    for key in PARTS[1:]:
        z = rows[key]
        if z["flags"]:
            continue
        if key.split("-")[1]!=str(z["sides"]) or z["old"] or z["angle"]!=(-16 if key.endswith("-16") else 0):
            raise ValueError("Unexpected contract")
        checked[key] = fit.verify(z)
    return dict(tests=rows["tests"]["tests"],checked=checked,flags=[])


if __name__=="__main__":
    run("pointer-limit",PARTS,FILES,evaluate,review)
