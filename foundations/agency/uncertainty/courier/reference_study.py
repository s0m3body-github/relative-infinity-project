"""Verify the attaining preparations and bound by two independent representations."""
from fractions import Fraction as F
from . import reference as r, meter_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-reference"
FILES = [*parent.FILES,parent.__file__,*(D/y for y in ("returning.json","reference-plan.md",
        "reference-plan-push.json","reference.py","test_reference.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","reverse","tolerances",*(f"{mode}-{n}-{k}" for mode in ("any","sum")
         for n in (1,2,3,4,7) for k in (0,1,2,3))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_reference")
    if part=="reverse":
        state = r.erase()
        error = max(abs(v-(.5 if k=="copied" else 1.)) for k,v in state.items())
        return dict(flags=[] if error<1e-10 else ["record"],**state)
    if part=="tolerances":
        flags = []
        data = {}
        for mode in ("sum","any"):
            lo,hi = r.threshold(7,mode)
            scale = 10**14
            m = int(scale*lo[0])
            if not (lo[1]<F(1,100)<=hi[1] and F(m,scale)<=lo[0]<hi[0]<F(m+1,scale)):
                flags.append(mode)
            data[mode] = dict(lower=str(F(m,scale)),upper=str(F(m+1,scale)),value=float(lo[0]),
                     brackets=[[str(x) for x in end] for end in (lo,hi)])
        return dict(flags=flags,data=data)
    mode,n,k = part.split("-")
    n = int(n)
    a = (F(1,10000),F(1,50),F(1),F(10))[int(k)]
    shot = r.realize(n,mode,a)
    dense = r.spectrum(n,mode,a) if n<=4 else None
    failures = [] if max(shot["error"],dense or 0.)<1e-9 else ["spectrum"]
    if mode=="sum" and shot["p"]+1e-12<shot["independent"]:
        failures.append("construction")
    return dict(flags=failures,parameter=str(a),spectral=dense,**shot)


def review(rows):
    runs = [y for k,y in rows.items() if "-" in k]
    return dict(flags=[k for k,y in rows.items() if y["flags"]],tests=rows["tests"]["tests"],
          thresholds={k:y["value"] for k,y in rows["tolerances"]["data"].items()},
          reversal=rows["reverse"],worst=max(max(y["error"],y["spectral"] or 0.) for y in runs))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
