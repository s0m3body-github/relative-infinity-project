"""Causal sampling and held-out comparisons for the compact three-packet family."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from synthesis.consolidation.returns.pattern import information

base = Path("repo/publication/drafts/hidden-phase-review").resolve()
sys.path.insert(0,str(base))
import compact_field as m

sources = {name:sha(base/name) for name in ("compact_field.py","data/outgoing.json","prospective.md")}
sources.update(score=sha(Path(__file__)),cover=sha(Path(information.__file__)))
ANCHORS = [0,8,16,24,32]
TRIALS = [str(i)+"-"+str(k) for i in range(len(m.PANEL))
          for k in range(4 if i in ANCHORS else 3)]
LAWS = ("linear","thirring")
OBS = ("fixed","moving","array")
EPS = (.005,.01,.02)


def vector(group,law,view):
    return np.concatenate([np.atleast_1d(r[law][view]) for r in group])


def compare(rows,panels,anchors,times):
    flags = []
    metrics = {}
    codes,diagnostics = [],[]
    for (i,k),row in sorted(rows.items()):
        if (row["j"]!=m.PANEL[i] or (row["n"],row["m"])!=m.MESH[k]
            or tuple(r["time"] for r in row["records"])!=times):
            raise ArithmeticError("phase, mesh or timing mismatch")
        for r in row["records"]:
            t = r["time"]
            sites = [x for x in range(0,t+1,12) if 4*t<=100*x<=11*t]
            for law in LAWS:
                f = r[law]
                if (f["sites"]!=sites or not sites or len(f["array"])!=len(sites)
                    or any(t+abs(x)+12>r["deadline"]+1e-10 for x in sites+[m.ROWS[14.]["b"]*t])):
                    raise ArithmeticError("aperture or reporting")
                for name,val,limit in (("charge",abs(f["charge"]-2.4),1e-7),
                                       ("symmetry",f["mirror"],1e-8),("edge",f["edge"],1e-6)):
                    metrics[name] = max(metrics.get(name,0.),val)
                    if val>limit:
                        flags.append([i,k,t,law,name,val])
            z = r["thirring"]
            diagnostics.append(dict(j=row["j"],level=k,t=t,peak=z["peak_error"],
                matched=z["matched_error"],tail=z["tail_error"],cone=z["cone_error"],
                phase=[z[tag]["phase"] for tag in m.VARIANTS],
                local=[z[tag]["l2"] for tag in m.VARIANTS]))
    for panel,idx in panels.items():
        for law in LAWS:
            for view in OBS:
                for h,t in enumerate(times):
                    for mode in ("instant","history"):
                        def select(i,k):
                            history = rows[i,k]["records"]
                            return vector(history[h:h+1] if mode=="instant" else history[:h+1],law,view)
                        grids = [np.array([select(i,k) for i in idx]) for k in range(3)]
                        step = float(abs(grids[1]-grids[2]).max())
                        block = dict(panel=panel,law=law,observer=view,time=t,mode=mode,
                                     difference=[float(abs(grids[0]-grids[1]).max()),step])
                        for eps in EPS:
                            block[str(eps)] = dict(
                                bounds=[information.cover(y,eps)["classes"] for y in grids[:2]],
                                fine=information.cover(grids[2],eps),
                                sensitivity=information.cover(grids[2],eps,step))
                        codes.append(block)
    trends = []
    for h,t in enumerate(times):
        for k in (0,1,2):
            subset = [z for z in diagnostics if z["t"]==t and z["level"]==k]
            worst = {name:max(abs(r[name]) for r in subset) for name in ("peak","matched","tail","cone")}
            for key in ("phase","local"):
                worst[key] = [max(abs(z[key][j]) for z in subset) for j in range(len(m.VARIANTS))]
            worst["wins"] = [sum(z["local"][0]<z["local"][j] for z in subset)
                             for j in range(1,len(m.VARIANTS))]
            trends.append(dict(t=t,level=k,count=len(subset),**worst))
    crosses = []
    for i in anchors:
        for h,t in enumerate(times):
            def diff(l,r):
                x,y = [rows[i,k]["records"][h]["thirring"] for k in (l,r)]
                return dict(phase=x["corrected"]["phase"]-y["corrected"]["phase"],
                            charge=x["matched"]-y["matched"],peak=x["peak_error"]-y["peak_error"],
                            array=float(abs(np.array(x["array"])-np.array(y["array"])).max()))
            crosses.append(dict(j=m.PANEL[i],time=t,time_step=diff(1,3),space_step=diff(3,2)))
    return dict(flags=flags,errors=metrics,trends=trends,mesh=crosses,codes=codes,
                variants=m.VARIANTS,panels={k:[m.PANEL[i] for i in idx] for k,idx in panels.items()},
                residuals=diagnostics)


def audit():
    pilot = json.loads((base/"data/phase-controls.json").read_text())
    if not pilot["passed"]:
        raise ArithmeticError("short controls")
    rows = {}
    for trial in pilot["controls"]:
        i,k = m.PANEL.index(trial["j"]),m.MESH.index((trial["n"],trial["m"]))
        rows[i,k] = dict(trial,records=trial["records"][-1:])
    check = compare(rows,{"test":[8,16,24]},[8,16,24],(200,))
    manifest = json.loads(Path("rip_queue/studies/recurring-apertures.json").read_text())
    if sorted(TRIALS)!=sorted(manifest["stages"][0]["grid"]["trial"]):
        raise ArithmeticError("incomplete trial manifest")
    evidence("summary",dict(sources=sources,expected=len(TRIALS),**check))
    verdict("gap" if check["flags"] else "pass")


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="audit":
        audit()
    elif len(sys.argv)>1:
        trial = sys.argv[1]
        if trial not in TRIALS:
            raise ValueError(trial)
        i,k = map(int,trial.split("-"))
        row = m.history(i,k)
        evidence("reading",dict(parameters=dict(trial=trial),sources=sources,row=row))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-apertures-run",dict(trial=TRIALS),
                                 lambda r:r["sources"]==sources)
        rows = {tuple(map(int,t.split("-"))):p["row"] for (t,),p in parents.items()}
        panels = dict(uniform=list(range(len(m.UNIFORM))),
                      geometric=[m.PANEL.index(x) for x in sorted(
                          {14+s*4.**-k for k in range(9) for s in (-1,1)}|{14.})])
        score = compare(rows,panels,ANCHORS,m.TIMES)
        evidence("codes",dict(panels=score["panels"],codes=score.pop("codes")))
        evidence("residuals",dict(residuals=score.pop("residuals"),variants=m.VARIANTS))
        evidence("summary",dict(sources=sources,inputs=inputs,**score))
        verdict("gap" if score["flags"] else "diagnostic")
