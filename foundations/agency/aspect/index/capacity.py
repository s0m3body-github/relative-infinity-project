"""Does an index that asks for both returned open outcomes and kept inputs grow with the size of the system?"""
import json
from math import log,log2
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import edge

HERE = Path(__file__).parent
NAME = "agency-index-capacity-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"capacity.py":sha(HERE/"capacity.py"),"edge.py":sha(HERE/"edge.py")}
SIZES,SHARES,LEVELS = (128,256,512,1024,2048),("0.14","0.18","0.22","0.26"),("0.5","1")


def run(part):
    n,mode,share,level = part.split(":")
    n = int(n)
    edge.N,edge.STORED,edge.CUE = n,(8 if mode=="fixed" else n//32),5*n//8
    edge.TRIALS = 400 if n<=512 else 160
    row = edge.run(f"{share}:{level}")
    row.update(units=float(n),stored_patterns=float(edge.STORED),bits_available=log2(edge.STORED))
    return row


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for mode in ("fixed","grow"):
        best = {}
        for n in SIZES:
            cells = {f"{s}:{l}":rows[f"{n}:{mode}:{s}:{l}"] for s in SHARES for l in LEVELS}
            for z in cells.values():
                z["both_bits"] = z["late_return_count"]*z["kept_bits"]
                z["both_bits_late"] = z["late_return_count"]*z["kept_bits_late"]
            top = max(cells,key=lambda k:cells[k]["both_bits"])
            best[str(n)] = dict(point=top,**{k:cells[top][k] for k in ("late_return_count","kept_bits","kept_bits_late","both_bits",
                                                                         "both_bits_late","stored_patterns","patterns_visited")},
                                largest_late=max(z["both_bits_late"] for z in cells.values()))
        x = np.log([float(n) for n in SIZES])
        fit = lambda key:float(np.polyfit(x,np.log([max(best[str(n)][key],1e-9) for n in SIZES]),1)[0])
        out[mode] = dict(by_size=best,exponent_of_both_bits=fit("both_bits"),exponent_of_kept_bits=fit("kept_bits"),
                         exponent_of_returns=fit("late_return_count"))
    return dict(sources=SOURCES,inputs=ids,modes=dict(fixed="eight stored patterns at every size",grow="one stored pattern per 32 units"),
                result=out,raw=rows,
                scope="The best point of a coarse grid over stored share and noise at each size. The product multiplies late returns per "
                      "reversed outcome by bits of a cued pattern recalled, averaged over lags. The grid may miss the ridge at some sizes.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
