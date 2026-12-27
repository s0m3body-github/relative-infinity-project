"""Fresh measurement and action controls plus exact old and new certificate checks."""
from pathlib import Path
from importlib import import_module
import json
from ..circulation import scale, scale_study
from ..witness.baseline_study import compare
from synthesis.consolidation.world.relational.reflector.batch import run

NAME = "agency-returncheck"
D = Path(__file__).parent
C = scale_study.D
OLD = ("flight","local","game","policy","target","service")
MODULES = {k:import_module("..circulation."+k+"_study",__package__) for k in OLD}
FILES = [D/"__init__.py",D/"protocol.md",D/"plan-push.json",*scale_study.FILES,
         scale_study.__file__,C/"scale.json",C/"prior.json",C/"idle.patch",C/"local-first.json",
         *(path for k,m in MODULES.items() for path in (*m.FILES,m.__file__,C/(k+".json"))),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = [k+"-"+str(j) for k in OLD for j in range(10)]+[f"n{i}" for i in range(1,33)]


def archive(f):
    return json.loads(f.read_bytes())["results"]


def evaluate(part):
    if part[0]=="n":
        n = int(part[1:])
        before = archive(C/"prior.json" if n>16 else C.parent/"integrate"/"optimal.json")[part]
        # Bring the previous 52-bit denominator to 70 bits without rounding.
        old = scale.verify(n,[int(x)<<18 for x in before["weight"]])
        checks = [scale.verify(n,list(map(int,row["weight"]))) for row in
                  archive(C/"scale.json").values() if row.get("n")==n]
        assert old["ok"]==before["exact"]==(n<=25)
        assert len(checks)==3*int(n>=25) and all(t["ok"] for t in checks)
        return dict(flags=[],old=old,checks=checks)
    k,j = part.split("-")
    m = MODULES[k]
    saved = archive(C/(k+".json"))
    errors = {}
    for key in m.PARTS[int(j)::10]:
        trial = json.loads(json.dumps(m.evaluate(key)))
        assert not trial["flags"]
        errors[key] = compare(trial,saved[key])
    return dict(flags=[k for k,v in errors.items() if v>1e-9],errors=errors)


def review(rows):
    bad = [i for i in range(1,33) if not rows[f"n{i}"]["old"]["ok"]]
    return dict(flags=[k for k,v in rows.items() if v["flags"]],
                sizes={k:len(m.PARTS) for k,m in MODULES.items()},old_misses=bad,
                worst=max(v for y in rows.values() for v in y.get("errors",{}).values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
