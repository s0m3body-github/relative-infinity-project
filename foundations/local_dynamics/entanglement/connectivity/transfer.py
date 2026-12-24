"""One rule, independent apparatus inputs, frozen signed transfers."""
import json
import math
from pathlib import Path
import numpy as np
from ..batch import main
from ..pairs import read
from .link import chain, contrast, delft
from .source import graph, tables

ROOT = Path(__file__).parent
REFERENCE = ROOT.parent / "delft-evidence.json"


def clamp(x):
    return min(1.,max(0.,x))


def ion_series(points,anti,g,p,*,lever=None):
    # The N=2 CHSH point fixes one visibility for all longer chains of that source.
    if lever is None:
        lever = {j:j-chain(j,anti,g,p) for j in points}
    v0,s0 = points[2]
    required = (2-v0)/lever[2]
    v = clamp(required)
    sd = s0/abs(lever[2])
    rows = {}
    low,high = 0.,1.
    for j,(obs,err) in sorted(points.items()):
        y = j-v*lever[j]
        a,b = sorted(((j-obs-2*err)/lever[j],(j-obs+2*err)/lever[j]))
        low,high = max(low,a),min(high,b)
        joint = math.hypot(err,sd*lever[j])
        rows[str(j)] = dict(prediction=y,observed=obs,error=err,signed=y-obs,
                            required_v=[a,b],z_raw=(y-obs)/err,
                            z_with_calibration=(y-obs)/joint if j!=2 else None)
    held = [r for j,r in rows.items() if j!="2"]
    return dict(v=v,required=required,sd=sd,training_residual=rows["2"]["signed"],
                rows=rows,common_bounds=[low,high],common_possible=bool(low<=high),
                held=len(held),missed=[j for j,r in rows.items()
                                      if j!="2" and abs(r["z_with_calibration"])>2],
                rms=math.sqrt(sum(r["signed"]**2 for r in held)/len(held)))


def trials(g,p,*,response=delft):
    packet = json.loads(REFERENCE.read_bytes())
    if packet["run"]["id"]!="70e87ae252654171a2f8d640bd24bedf":
        raise ValueError("Wrong Delft reduction")
    train,test = packet["files"]["summary.json"]["data"]["primary"]
    control = response(0,g,p)
    mean = sum(t*c for t,c in zip(train["minus"]["settings"],control))/train["n"]
    required = (2*train["wins"]/train["n"]-1)/mean
    v = clamp(required)
    out = {}
    for h,name in enumerate(("minus","plus")):
        part = test[name]
        predicted = [v*a for a in response(h,g,p)]
        residuals = [x-y for x,y in zip(predicted,part["signed"])]
        expected = sum(n*(1+x)/2 for n,x in zip(part["settings"],predicted))
        ll = 0.
        for n,r,e in zip(part["settings"],part["signed"],predicted):
            k = round(n*(1+r)/2)
            q = max(1e-14,min(1-1e-14,(1+e)/2))
            ll += k*math.log(q)+(n-k)*math.log(1-q)
        out[name] = dict(prediction=predicted,residuals=residuals,expected=expected,
                         log_score=ll,observed=round(sum(n*(1+r)/2 for n,r in
                                                        zip(part["settings"],part["signed"]))))
    return dict(required=required,v=v,unscaled_S=sum(control),parts=out,
                observed=test["wins"],expected=sum(d["expected"] for d in out.values()))


def molecular(panel,g,p):
    # Ruttley pulse convention and the same three controls on the opposite source.
    def f(k,t):
        return contrast(t-(math.pi/2 if k=="e" else 0.),-t,k=="f",g,p)
    other = "f" if panel=="e" else "e"
    training = [r for r in read(other)[0] if r["role"]=="control3"]
    a = np.array([f(other,r["phase_rad"]) for r in training])
    raw = float(a @ [r["observed"] for r in training]/(a@a))
    v = clamp(raw)
    hold = [r for r in read(panel)[0] if r["role"]=="held"]
    delta = [v*f(panel,r["phase_rad"])-r["observed"] for r in hold]
    sims = [r["standard_minus_observed"] for r in hold]
    return dict(v=v,required=raw,held=len(delta),signed=delta,
                phase=[r["phase_rad"] for r in hold],reference_signed=sims,
                rms=float(np.mean(np.square(delta))**.5),
                sim_rms=float(np.mean(np.square(sims))**.5))


def run(power,grid):
    g,p = int(grid),float(power)
    ions = {label:ion_series(rows,label!="minus",g,p) for label,rows in graph().items()}
    # A separate randomized day. Do not mix it into the fixed-setting series.
    ions["plus"]["randomized6_prediction"] = 6-ions["plus"]["v"]*(6-chain(6,True,g,p))
    return dict(ions=ions,delft=trials(g,p),molecules={k:molecular(k,g,p) for k in "ef"})


def reduce(rows):
    if abs(rows["2","0"]["delft"]["expected"]-240)>1e-6:
        raise ValueError("Delft calibration failed")
    rows["0","0"] = run("0","0")
    def brief(r):
        return dict(ions={k:dict(rms=v["rms"],missed=v["missed"],v=v["v"],
                                 common=v["common_possible"],training=v["training_residual"])
                          for k,v in r["ions"].items()},
                    delft=[r["delft"][k] for k in ("unscaled_S","v","expected")],
                    molecular={k:v["rms"] for k,v in r["molecules"].items()})
    return dict(summary={"/".join(k):brief(v) for k,v in sorted(rows.items())},
                standard=rows["2","0"],finite=rows["2","256"],local=rows["0","0"])


if __name__=="__main__":
    main(run,reduce)
