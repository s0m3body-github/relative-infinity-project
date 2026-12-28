"""A single body receives a lateral impulse from the same clock releases."""
import json

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..crossing import E0
from ..releases import counts, original
from .pointer import transit, observe
from .track import Shaped, free, target
from .transit_study import GRID, FINE, SAME, PRIOR, CHECK, RATES, WIDE, HERE, FILES as ORIGINAL

PARTS=["tests","stability",*GRID,*FINE,*PRIOR,*CHECK]
FILES=[*ORIGINAL,*(HERE/f for f in ("pointer.py","test_pointer.py","transit_study.py","transit.json")),
       "rip_queue/studies/present-deflection.json","rip_queue/recipes/present-deflection-run.json",
       "rip_queue/recipes/present-deflection-score.json"]


def stability():
    """Check actual negative directions independently of the earlier norm gate."""
    a=target()
    points=8192
    u=np.arange(points)[:,None]/points
    out=dict(flags=[],checks={})
    for order in range(3):
        t=Shaped(a,order)
        b,d=t.profile(u)
        bounds=t.bounds()
        for name,z,lip in (("axial",b,bounds["gradient"]),("side",d/32,bounds["curvature"]/32)):
            values=np.linalg.eigvalsh(z)
            i,j=np.unravel_index(abs(values).argmax(),values.shape)
            peak=values[i,j]
            v=np.linalg.eigh(z[i])[1][:,j]
            signed=1-float(abs(peak))
            loss=lip/(2*points)
            out["checks"][name+str(order)]=dict(at=float(u[i,0]),value=float(peak),v=v.tolist(),
                       rayleigh=float(v@z[i]@v),sample_min=signed,lower=signed-loss)
            if signed-loss<=0:
                out["flags"].append([name,order,"negative" if signed<0 else "unresolved"])
    return out


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_pointer")
    if part=="stability":
        return stability()
    src=json.loads((HERE/"transit.json").read_text())["results"][part]
    if part in GRID+FINE:
        x=np.array([s["release"] for s in src["flight"]])*1.e5
    else:
        from .transit_study import releases
        info={}
        x=releases(part,info)
        if info["keys"]!=src["keys"]:
            raise ValueError("changed ordering")
    a=target()
    if not np.allclose(original(x,a),src["linear"],rtol=0.,atol=1.e-8):
        raise ValueError("changed target or inputs")
    t=Shaped(a,1)
    data={}
    flags=[]
    limits=[]
    def send(profile,groups,energy=E0):
        # Batch trajectories with different initial data, no shared mechanical state.
        r,h,b=(np.repeat(v,len(x)) for v in zip(*groups.values(),strict=True))
        xs=np.tile(x,(len(groups),1))
        def fly(n,timed=False):
            return transit(xs,profile,n,r,h,b,energy,timed)
        coarse=fly(1024)
        one=fly(2048)
        two=fly(2048,True)
        diff=float(max(max(abs(one.kick-two.kick)),max(abs(one.kick-coarse.kick))))
        defect=float(max(max(abs(one.defect)),max(abs(two.defect))))
        limits.append([diff,defect,float(min(one.minimum)),float(max(abs(one.drift)))])
        for i,k in enumerate(groups):
            s=slice(i*len(x),(i+1)*len(x))
            if np.any(observe(one.kick[s])!=observe(two.kick[s])):
                flags.append(["sign",k])
            data[k]=dict(kick=one.kick[s].tolist(),drift=one.drift[s].tolist(),
                         forward=one.forward[s].tolist(),settings=[*groups[k],energy])
        if max(diff,defect)>.01:
            flags.append(["numerics",diff,defect])
    many=part in GRID+PRIOR
    rates=WIDE if many else RATES if part in FINE else (100,)
    settings={str(k):(k/100,0.,0.) for k in rates}
    if many:
        for i in (-1,1):
            for m in (1,10,100):
                settings[f"angle{i*m}"]=(1.,i*m*1.e-6,0.)
            settings[f"shift{i}"]=(1.,0.,i*.005)
    send(t,settings)
    nominal=np.array(data["100"]["kick"])
    if many:
        send(t,{"low":(1.,0.,0.)},E0/10)
        send(Shaped(-a,1),{"mirror":(1.,0.,0.)})
        if np.max(abs(nominal+data["mirror"]["kick"]))>1.e-8:
            flags.append("reflection")
        send(Shaped(a,0),{f"plain{k}":(k/100,0.,0.) for k in RATES})
        second=Shaped(a,2)
        if second.bounds()["gradient"]<32:
            send(second,{f"second{k}":(k/100,0.,0.) for k in RATES})
    if part=="matched":
        send(Shaped(np.zeros_like(a),1),{"off":(1.,0.,0.)})
        if any(data["off"]["kick"]):
            flags.append("inactive")
        g=1.e-4
        send(Shaped(g*a,1),{"weak":(1.,0.,0.)})
        if np.max(abs(np.array(data["weak"]["kick"])/g-src["linear"]))>.001:
            flags.append("variation")
    if part=="reset" and not np.array_equal(nominal[::2],nominal[1::2]):
        flags.append("replacement")
    linear={str(k):(original(x,free(t,k/100)[0])/(k/100)).tolist() for k in rates}
    return dict(flags=flags,readings=data,linear=linear,
                error=max(z[0] for z in limits),defect=max(z[1] for z in limits),
                minimum=min(z[2] for z in limits),drift=max(z[3] for z in limits))


def scores(rows,keys):
    readings=[rows[k] for k in keys]
    series={k:np.concatenate([v["readings"][k]["kick"] for v in readings])
            for k in readings[0]["readings"]}
    result={name:counts(observe(z)) for name,z in series.items()}
    for k in readings[0]["linear"]:
        expected=np.concatenate([v["linear"][k] for v in readings])
        result["linear"+k]=counts(observe(expected))
        result["error"+k]=float(max(abs(series[k]-expected)))
    if "101" in series:
        result["all"]=sum(int(all(observe(series[str(k)])[i]==i%2 for k in RATES))
                          for i in range(len(series["100"])))
    return result


def review(rows):
    flags=[]
    fresh=scores(rows,GRID)
    if min(fresh[str(k)][0] for k in RATES)<112:
        flags.append("transverse forecast")
    src=json.loads((HERE/"transit.json").read_text())["results"]
    keys=src["mesh"]["keys"]
    values=[rows[k] for k in GRID+FINE+PRIOR+CHECK]
    return dict(flags=flags,tests=rows["tests"]["tests"],fresh=fresh,prior=scores(rows,PRIOR),
                same=scores(rows,SAME),fine=scores(rows,FINE),
                mesh=[rows["mesh"]["readings"]["100"]["kick"][keys.index(f"{n}_75")*2]
                      for n in (16,32,48,64,80,96,128)],
                control={k:scores(rows,[k]) for k in CHECK if k!="mesh"},
                error=max(z["error"] for z in values),defect=max(z["defect"] for z in values),
                minimum=min(z["minimum"] for z in values),drift=max(z["drift"] for z in values))


if __name__=="__main__":
    run("present-deflection",PARTS,FILES,evaluate,review)
