"""Compare the forces issuing each prescribed displacement with the spectral reading."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import real,smooth

HERE = smooth.HERE
RECIPE = HERE.parents[8]/"rip_queue/recipes/world-drive-direct-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("checks.py","checks.json","test_real.py","real.py","direct.py","direct.md",
         "../../adjusted.py")
SOURCES = {**smooth.SOURCES,**{k:sha(HERE/k) for k in FILES},"direct_recipe":sha(RECIPE)}
COLUMNS = ["work","actuator","source","static","meter","component","final_energy","peak_meter"]
TOL = 1.e-10


def score():
    data,ids = collect("world-drive-direct-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = json.loads((HERE/"checks.json").read_bytes())
    flags = [] if tests["ok"] else ["tests"]
    maximum,rows,counts,examples = {},{},{},{}
    def verify(tag,value):
        x = float(abs(value))
        maximum[tag] = max(maximum.get(tag,0.),x)
        if x>TOL or not np.isfinite(x):
            flags.append([part,tag,x])
    for part in GRID["part"]:
        row = data[part,]["row"]
        rows[part] = row
        for tag,x in row["errors"].items():
            verify(tag,x)
        case,kind,rule = part.rsplit("-",2)
        ref = data[case+"-native-four",]["row"]
        n,w,shape,pl,axis,step,pulse = case.split("-")
        group = kind if rule=="four" else rule
        counts[group] = counts.get(group,0)+1
        if kind=="control":
            verify("individual_work",row["first"][0]+row["second"][0]-
                   .5*(ref["same"][0]+ref["opposite"][0]))
        elif kind=="mirror":
            for k in ("same","opposite"):
                verify("reflected",row[k][1]+ref[k][1])
                verify("reflected_work",row[k][0]-ref[k][0])
        elif kind=="fixed":
            verify("static_contrast",row["contrast"]-ref["contrast"])
            examples[case] = [row[k][1]-ref[k][1] for k in ("same","opposite")]
        elif rule!="four":
            for k in ("same","opposite"):
                verify("instrument",np.max(abs(np.array(row[k][:4])-ref[k][:4])))
        elif axis=="body":
            verify("body",row["contrast"])
        elif pulse=="spike" and shape=="sphere" and axis=="axis":
            item = smooth.EXACT["rows"][str(2*int(n)//int(w))][pl][step]
            jac = 2*np.pi*int(n)**4/(smooth.s.c.TIMES[step]*smooth.M*smooth.W)
            verify("algebraic",row["contrast"]-item["value"][1]*jac)
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                columns=COLUMNS,counts=counts,calibration=examples,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = real.run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = max(z["errors"].values())>TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
