"""Fresh comparisons on both branches of the physical model, with the old failure."""
from pathlib import Path
from importlib import import_module
import json
from ..witness.baseline_study import compare
from quantum.energy_exchange.assembly.memory.transfer.repair import bath
from synthesis.consolidation.world.relational.reflector.batch import run

D = Path(__file__).parent
KEYS = ("cycle","order","motion","pair","probe","detector","drift","access","polarity")
MODULES = {k:import_module((bath.__name__+"." if k not in ("access","polarity")
           else __package__.rsplit(".",1)[0]+".witness.")+k+"_study") for k in KEYS}
NAME = "agency-originals"
FILES = [D/"protocol.md",D/"plan-push.json",D/"__init__.py",
         *(path for k,m in MODULES.items() for path in (*m.FILES,m.__file__,m.D/(k+".json"))),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = [k+"-"+str(j) for k,m in MODULES.items() for j in range(0,len(m.PARTS),4)]


def evaluate(part):
    k,j = part.split("-")
    m = MODULES[k]
    saved = json.loads((m.D/(k+".json")).read_bytes())["results"]
    errors,prior = {},[]
    for name in m.PARTS[int(j):int(j)+4]:
        target = saved[name]
        actual = json.loads(json.dumps(m.evaluate(name)))
        if k=="cycle" and name=="tests":
            for item in (actual,target):
                item["flags"] = sorted(x[0].split(".")[-1] for x in item["flags"])
            prior = actual["flags"]
            assert prior==["test_changed_delay","test_return"]
        else:
            assert not actual["flags"]
        errors[name] = compare(actual,target)
    return dict(flags=[k for k,v in errors.items() if v>1e-9],prior=prior,errors=errors)


def review(rows):
    return dict(flags=[k for k,v in rows.items() if v["flags"]],
                sizes={k:len(m.PARTS) for k,m in MODULES.items()},
                prior=rows["cycle-0"]["prior"],
                worst=max(e for v in rows.values() for e in v["errors"].values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
