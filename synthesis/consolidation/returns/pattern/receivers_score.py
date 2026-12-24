"""Reported results are retrospective targets from a separate implementation."""
from itertools import product
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from .review import read
from . import receivers as m

SOLER = [( .965151,-.965153,.106770),(.965128,-.965112,.106796),(.965128,-.965122,.106819)]
DRIFT = {"0":[.9373,.9373,.9369],"linear":[.9403,.9400,.9399]}
AMPLITUDE = {"0":[.3075,.2969,.3095],"linear":[.0690,.0333,.0223]}


def evaluate():
    source = m.archive()
    rows,hashes = collect("recurring-receivers-run",m.GRID,lambda r:r["inputs"]==source)
    groups,flags = {},[]
    for phase,law in product(m.GRID["phase"],m.GRID["law"]):
        grid = [rows[phase,law,n] for n in m.GRID["resolution"]]
        for r in grid:
            delta = {k:r["final"][k]-v for k,v in r["initial"].items()}
            if abs(delta["Q"])>1.e-7 or abs(delta["P"])>1.e-7 or abs(delta["E"])>.001:
                flags.append([r["parameters"],delta])
        key = phase+"/"+law
        tests = []
        last = grid[-1]["sides"]["right"]
        for i,a in enumerate(last["array"]):
            before = grid[-2]["sides"]["right"]["array"][i]
            opposite = grid[-1]["sides"]["left"]["array"][i]
            keys = ("positive","negative","ratio","intensity")
            item = dict(measured=a,mesh={k:a[k]-before[k] for k in keys},
                        side={k:a[k]-opposite[k] for k in keys},
                        ratio_error=a["ratio"]-last["predicted_ratio"])
            if key=="16/1":
                item["reported"] = SOLER[i]
                item["delta"] = [a[k]-v for k,v in zip(keys[:3],SOLER[i],strict=True)]
            if phase=="0" and law in DRIFT:
                item.update(reported_rate=DRIFT[law][i],delta_rate=a["positive"]-DRIFT[law][i],
                    spectral_delta=a["positive"]-.936920,reported_intensity=AMPLITUDE[law][i])
            tests.append(item)
        groups[key] = dict(tests=tests,grid=grid)
    # A two-element fibre of a density-only description. Units are percentage points.
    cases = read("bump")["cases"]
    loss = {}
    for law in m.GRID["law"]:
        a,b = (cases[law+"/"+s] for s in ("0","16"))
        loss[law] = dict(worst_case_minimum=.5*abs(a["percent"]-b["percent"]),
            coarse=.5*abs(a["percent"]-a["step"][0]-b["percent"]+b["step"][0]),
            best_constant=.5*(a["percent"]+b["percent"]))
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags,two_input_radius=loss)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
