"""Check the mixed-label formula on integer strips and continuous aperture forecasts."""
import sys
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review").resolve()
sys.path.insert(0,str(base))
import strip
import offsets

names = ("strip.py","offsets.py","chromatic.py","data/dilation-probes.json","data/outgoing.json")
sources = {name:sha(base/name) for name in names}
sources["driver"] = sha(Path(__file__))
grid = dict(part=list(map(str,range(33))))


def summary(found):
    groups = []
    for i in range(3):
        tests = [r["tests"][i] for r in found]
        values = {k:[r["roots"][k] for r in tests] for k in tests[0]["roots"]}
        values.update({k:[r[k] for r in tests] for k in ("edge_error","agreement","baseline","from_zero","tail")})
        values["advantage"] = [r["best"]["advantage"] for r in tests]
        groups.append(dict(threshold=tests[0]["threshold"],
               ranges={k:[min(v),max(v)] for k,v in values.items()},
               no_joint=[r["j"] for r in found if r["tests"][i]["best"]["advantage"]<=1e-8]))
    return groups


if __name__=="__main__":
    pairs = offsets.inputs()
    if len(sys.argv)>1:
        part = sys.argv[1]
        control = strip.checks(int(part),33)
        rows = [offsets.explore(r,t) for r,t in pairs[int(part)::33]]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,rows=rows,control=control))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-offsets-run",grid,lambda r:r["sources"]==sources)
        found = sorted([c for packet in parents.values() for c in packet["rows"]],key=lambda c:c["j"])
        strip.require([r["j"] for r in found]==[r["j"] for r,_ in pairs],"coverage")
        controls = [p["control"] for p in parents.values()]
        counts = {k:sum(r["tally"][k] for r in controls) for k in controls[0]["tally"]}
        example = next((r["example"] for r in controls if r["example"]),None)
        groups = summary(found)
        passed = bool(example and all(g["ranges"]["agreement"][1]<1e-7 and
                                      g["ranges"]["edge_error"][1]<1e-5 for g in groups))
        evidence("summary",dict(sources=sources,inputs=inputs,verified=passed,counts=counts,example=example,
            regression=controls[0]["regression"],groups=groups,profiles=len(found),reference=next(r for r in found if r["j"]==14.)))
        evidence("profiles",dict(rows=found))
        verdict("pass" if passed else "gap")
