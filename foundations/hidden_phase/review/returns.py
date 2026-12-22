"""Recompute finite counts and diagnose the four discrepant aperture decisions."""
import gzip
import json
from itertools import product
from pathlib import Path
import numpy as np
import compact_field as m
import offset_field as launch
from chromatic import check, controls, score

BASE = Path(__file__).parent/"data"


def load(series):
    return json.loads(gzip.decompress((BASE/(series+"-readings.json.gz")).read_bytes()))


def panel():
    x = load("panel")
    geo = sorted({14+s*4.**-k for k in range(9) for s in (-1,1)}|{14.})
    check(len(x)==140 and len(geo)==19 and len(m.PANEL)==45,"roster")
    for trial,row in x.items():
        i,k = map(int,trial.split("-"))
        check((row["n"],row["m"])==m.MESH[k] and row["j"]==m.PANEL[i],"mesh")
        check(0<=k<3 or (k==3 and i in range(0,33,8)),"anchors")
        for t,r in zip(m.TIMES,row["records"],strict=True):
            check(t==r["time"] and abs(1.11*t+12-r["deadline"])<1e-10,"deadline")
            for law in ("linear","thirring"):
                v = r[law]
                check(abs(v["charge"]-2.4)<=1e-7 and v["edge"]<=1e-6 and
                      v["mirror"]<=1e-8,"field guard")
                check(v["sites"]==[p for p in range(0,t+1,12) if 4*t<=100*p<=11*t]
                      and len(v["array"])==len(v["sites"]),"array")
    counts = []
    panels = {"uniform":m.UNIFORM,"geometric":geo}
    for group,law,view,h,mode in product(panels,("linear","thirring"),("fixed","moving","array"),
                                         range(5),("history","instant")):
        def vec(j,k):
            rows = x[f"{m.PANEL.index(j)}-{k}"]["records"]
            values = rows[:h+1] if mode=="history" else rows[h:h+1]
            return [y for r in values for y in (r[law][view] if view=="array" else [r[law][view]])]
        prev = None
        for k in range(3):
            values = [vec(j,k) for j in panels[group]]
            for width in (1,2,4):
                result = score(values,width,prev if k==2 else None)
                counts.append(dict(panel=group,law=law,observer=view,time=m.TIMES[h],
                                   mode=mode,level=k,width=width,**result))
            prev = values
    errors = []
    for h,t in enumerate(m.TIMES):
        z = np.array([[x[f"{i}-2"]["records"][h]["thirring"][name]["l2"]
                       for name in m.VARIANTS] for i in range(45)])
        errors.append(dict(time=t,worst=z.max(axis=0).tolist(),
                           wins=(z[:,0:1]<z[:,1:]).sum(axis=0).tolist()))
    return dict(counts=counts,errors=errors)


def refined():
    raw = load("sensitive")
    check(set(raw)==set(map(str,range(10))),"pair trials")
    flags,gaps = [],[]
    for k in range(5):
        a,b = (raw[str(2*k+i)] for i in range(2))
        check((a["phase"],b["phase"])==(14.8125,14.875)
              and a["mesh"]==b["mesh"],"pair")
        for t,p,q in zip(m.TIMES[:3],a["records"],b["records"],strict=True):
            for r,obs in ((a,p),(b,q)):
                check(obs["time"]==t,"pair time")
                if (abs(obs["charge"])>1e-7 or obs["edge"]>1e-6 or
                    abs(obs["spectral"]-obs["other"])>1e-8 or obs["reflection"]>1e-8):
                    flags.append([r["phase"],r["mesh"],obs])
            gaps.append(dict(mesh=a["mesh"],time=t,gap=p["spectral"]-q["spectral"]))
    check(len(flags)==4 and all(abs(x["gap"])<.02 for x in gaps),"retain original flags")
    return dict(flags=flags,gaps=gaps)



def heldout():
    x = load("launch")
    table = json.loads((BASE/"launch-forecast.json").read_bytes())["table"]
    phases,picked = table["phases"],table["selected"]
    check((phases,[{k:v for k,v in c.items() if k!="contrast"} for c in picked])==
          (launch.select()[0],[{k:v for k,v in c.items() if k!="contrast"} for c in launch.select()[1]]),
          "selection")
    check(table["times"]==launch.TIMES.tolist() and table["offsets"]==launch.OFFSETS,"schedule")
    out = launch.compare(phases,picked,x)
    check(not out["flags"],"field guards")
    grids = [np.array([x[f"{i}-{k}"]["records"]["thirring"] for i in range(21)]) for k in range(3)]
    y = grids[-1]
    pred = launch.predictions(phases)
    for name,p in pred.items():
        check(launch.edges(p,2).tolist()==table[name]["incompatible"] and
              np.max(abs(launch.contrasts(p)-table[name]["contrast"]))<1e-12,"forecast")
    p = pred["full"]
    check(out["thirring"]["full"]["mismatches"]==4 and
          out["thirring"]["common"]["mismatches"]==9,"direct scores")
    times = launch.TIMES
    critical = []
    step = out["thirring"]["fine_step"]
    for i,r,w in np.argwhere(launch.edges(p,2)!=launch.edges(y,2)).tolist():
        j = r+3
        def delta(a):
            return a[i,:,w]-a[j,:,w]
        d,g = delta(y),delta(p)
        h,k = int(abs(d).argmax()),int(abs(g).argmax())
        passes = abs(d)>.02
        check(abs(d[h])>.02 and abs(g[k])<.02,"miss direction")
        signed = [float(y[l,h,w]-p[l,h,w]) for l in (i,j)]
        critical.append(dict(pair=[i,j],phases=[phases[i],phases[j]],index=w,z=launch.OFFSETS[w],
              model_peak=int(times[k]),model_signed=float(g[k]),field_at_model=float(d[k]),
              peak=int(times[h]),actual_signed=float(d[h]),model_at_actual=float(g[h]),
              error_at_actual=signed,by_mesh=[float(max(abs(delta(a)))) for a in grids],
              peak_gain=float(abs(d[h])-abs(d[k])),slack=float(abs(d[h])-.02),
              above_global_step=bool(abs(d[h])>.02+2*step),
              first=int(times[passes][0]),last=int(times[passes][-1]),above=int(passes.sum())))
    # Post hoc schedules. Apply identical sampling or averaging to the forecast and field.
    def diagnostic(a,b):
        A,B = launch.contrasts(a),launch.contrasts(b)
        check(min(abs(A-.02).min(),abs(B-.02).min())>1e-13,"near-boundary float")
        return dict(missed=int(((A>.02)&(B<=.02)).sum()),extra=int(((A<=.02)&(B>.02)).sum()),
                    max_error=float(abs(a-b).max()),changed=int(((A>.02)!=(launch.contrasts(y)>.02)).sum()))
    def avg(a,n):
        return np.lib.stride_tricks.sliding_window_view(a,n,axis=1).mean(axis=-1)
    diagnostics = dict(critical=critical,
       mesh=[diagnostic(a,p) for a in grids],
       strides=[dict(stride=l,offset=k,**diagnostic(y[:,k::l],p[:,k::l]))
                 for l in (2,4,8) for k in range(l)],
       windows=[dict(samples=n,**diagnostic(avg(y,n),avg(p,n))) for n in (3,5,9,17)])
    return dict(frozen=out,diagnostics=diagnostics)


def replay():
    controls()
    results = dict(panel=panel(),refinement=refined(),launch=heldout())
    return results


if __name__=="__main__":
    print(json.dumps(replay(),allow_nan=False))
