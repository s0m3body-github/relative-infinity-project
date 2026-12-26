"""Parallel frozen forecasts and local conservation controls."""
from . import bench as b
from .. import certificate as c
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = [(size,r) for size in (3,5) for r in (1,2)]
PARTS = (["tests"]+[f"clock-{t}" for t in (0,360,600,840,1200)]+
         [f"{s}-{r}-{k}" for s,r in D for k in range(104,121)])
FILES = [*(c.HERE/"receiver"/p for p in ("test_pointer.py","protocol.md","pointer.py",
                                           "manufacture.py","clock.py","bench.py")),
         *(c.HERE/p for p in ("certificate.py","counting.py","five.py","transfer.py",
                              "transfer.json","five.json")),
         "rip_queue/recipes/pointer-motion-run.json","rip_queue/recipes/pointer-motion-score.json",
         "rip_queue/studies/pointer-motion.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_pointer")
    if part.startswith("clock-"):
        t = int(part.split("-")[1])
        q = b.clock.benchmark(t)
        q["direct"] = max(b.direct(i,t) for i in (0,1))
        q["flags"] = [f for f in ("direct","energy","norm","amplitude","second") if q[f]>1e-9]
        return q
    return b.row(*map(int,part.split("-")))


def review(rows):
    specs = {f"{s}-{r}":b.device(s,r) for s,r in D}
    flags = []
    for s,r in D:
        name = f"{s}-{r}"
        for k in range(104,121):
            x = rows[f"{name}-{k}"]
            if (x["n"],x["size"],x["sides"],x["phase"])!=(specs[name]["n"],s,r,k):
                raise ValueError("Inconsistent device")
            if len(x["read"])!=r*4 or specs[name]["outside"]>1e-10:
                flags.append(f"{name}-{k}")
    return dict(specs=specs,tests=rows["tests"]["tests"],flags=flags)


if __name__=="__main__":
    run("pointer-motion",PARTS,FILES,evaluate,review)
