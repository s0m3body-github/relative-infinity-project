"""Replay both physical and adverse controls on the parent record."""
from importlib import import_module
from pathlib import Path
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from quantum.energy_exchange.assembly.memory.transfer import repair
from ..courier import reference_study as c

NAME = "agency-repairs"
D = Path(__file__).parent
OLD = {k:import_module(repair.__name__+"."+k+"_study")
       for k in ("block","flight","segment","schedule","store","witness")}
FILES = [*c.FILES,c.__file__,c.D/"reference.json",
         *(D/y for y in ("__init__.py","protocol.md","plan-push.json")),
         *(path for k,m in OLD.items() for path in (*m.FILES,m.__file__,m.D/(k+".json"))),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(k+"-"+str(i) for k,m in OLD.items() for i in range(len(m.PARTS)))]


def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        return max((compare(x[k],v) for k,v in y.items()),default=0.)
    if isinstance(y,list):
        assert len(x)==len(y)
        return max((compare(a,b) for a,b in zip(x,y)),default=0.)
    if isinstance(y,float):
        return abs(x-y)
    assert x==y,(x,y)
    return 0.


def evaluate(part):
    if part=="tests":
        return tests(c.__package__+".test_reference",c.__package__+".test_returning")
    k,i = part.split("-")
    m = OLD[k]
    name = m.PARTS[int(i)]
    frozen = json.loads((m.D/(k+".json")).read_bytes())["results"][name]
    actual = json.loads(json.dumps(m.evaluate(name)))
    error = compare(actual,frozen)
    return dict(flags=actual["flags"]+([] if error<1e-10 else ["replay"]),error=error)


def review(rows):
    sizes = {k:len(m.PARTS) for k,m in OLD.items()}
    return dict(flags=[k for k,y in rows.items() if y["flags"]],parts=sizes,
                tests=rows["tests"]["tests"],worst=max(y.get("error",0.) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
