"""Run only withheld field preparations. Input hashes freeze all candidate receivers."""
from . import targets as t
from synthesis.consolidation.world.relational.reflector.batch import run, tests

MID = list(range(209,240,2))
PARTS = ["tests"]+[f"{m}-{k}" for m in (90,60) for k in MID]
FILES = [*(t.HERE/a for a in ("transfer.md","fits.json","test_mid.py","targets.py")),
         t.BASE/"field.py",t.wave.__file__,"rip_queue/recipes/pointer-mid-run.json",
         "rip_queue/recipes/pointer-mid-score.json","rip_queue/studies/pointer-mid.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_mid")
    m,k = map(int,part.split("-"))
    return t.field.trial("fourth",m,k/8,600)


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Missing propagation")
    delta = {}
    for k in MID:
        def target(m):
            row = rows[f"{m}-{k}"]
            if row["phase32"]*8!=k or row["m"]!=m:
                raise ValueError("Incorrect preparation")
            q = row["snapshots"][-1]
            return q["right"]+q["left"]
        delta[str(k)] = [a-b for a,b in zip(target(60),target(90),strict=True)]
    return dict(tests=rows["tests"]["tests"],delta=delta,
                change=max(abs(v) for row in delta.values() for v in row),
                drift=max(r.get("drift",0.) for r in rows.values()),
                symmetry=max(r.get("symmetry",0.) for r in rows.values()),
                flags=[k for k,d in delta.items() if max(map(abs,d))>.00006])


if __name__=="__main__":
    run("pointer-mid",PARTS,FILES,evaluate,review)
