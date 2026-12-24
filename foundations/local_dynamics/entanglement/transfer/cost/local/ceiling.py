"""Bounds from positive pre-selection masses over continuous dephasing ranges."""
from itertools import product
import numpy as np
from .. import device,joint
from ... import receiver
from . import link

PRIMARY = "perfect/count/matched/accepted"


def state(k,w,acceptance,limit):
    ratio = link.target(k,w,True)[2]/link.target(k,15.,True)[2] if acceptance=="count" else 1.
    rho = link.optical(k,w,True,ratio,.9 if limit=="archive" else 1.)
    angle = np.radians(21. if k=="AB" else 12.)
    if limit=="stable":
        rho[1,2] *= np.exp(angle**2/2)
    if limit in ("upper","single"):
        rho[1,2] = np.sqrt(rho[1,1]*rho[2,2])
        if limit=="single":
            rho[1,2] *= np.exp(-angle**2/2)
    rho[2,1] = rho[1,2]
    if np.linalg.eigvalsh(rho).min() < -1e-12:
        raise ArithmeticError("nonphysical source")
    return rho


def vertices(states,floors,timing,bar):
    times,history = (("average",link.history("redistribute")) if timing=="matched" else
                     ("average",None) if timing=="original" else (timing,None))
    pairs = [tuple(link.phase(r,s) for r,s in zip(states,weights,strict=True))
             for weights in product(*[(lo,1.) for lo in floors])]
    return np.array([device.source_corners(pair,times,bar,history)[0] for pair in pairs])


def limits(cells,w,kind):
    # Rows are extreme pairs, columns are signed inputs. Upper bound holds for
    # every common convex mixture, even though only some mixtures factor.
    x = cells.mean(axis=(1,2)) if kind=="equal" else cells.reshape(-1,6,5,2)
    def interval(raw,obs):
        n,d = raw[:,:,0],raw[:,:,1]
        lower,upper = 1-joint.outcome_bound(d-n,d),joint.outcome_bound(n,d)
        y,u = obs
        return dict(bounds=[lower,upper],measurement=[y,u],
                    offsets=[(lower-y)/u,(upper-y)/u],
                    excluded=bool(upper+1e-12<y-2*u or lower-1e-12>y+2*u))
    out = {}
    gates = receiver.gates()
    name = link.GATES[w]
    cond = x[:,:,0]+x[:,:,2]
    for group,tag,data in (("pooled",name,cond),("unconditional",name+" (unconditional)",x[:,:,4])):
        for j,k in enumerate(device.PANEL):
            signs = data if k=="avg" else data[:,2*j:2*j+2]
            out[group+"/"+k] = interval(signs,gates[tag][k])
    if w==15.:
        for i,k in enumerate(device.FOUR):
            out["outcomes/"+k] = interval(x[:,:,i],receiver.messages()[k])
        for i,(k,obs) in enumerate(device.readings()["six"].items()):
            out["six/"+k] = interval(cond[:,i:i+1],obs)
    return out


def run(limit,acceptance,timing,bar):
    out = {}
    for w in link.GATES:
        states = [state(k,w,acceptance,limit) for k in link.LINKS]
        lo = []
        for k,rho in zip(link.LINKS,states):
            y,u,_ = link.target(k,w,True)
            lo.append(max(0.,link.factor(rho,y-2*u)))
        bands = {}
        for name,floors in (("unrestricted",[0.,0.]),("link",lo)):
            if max(floors)>1.:
                continue
            x = vertices(states,floors,timing,bar)
            bands[name] = {k:limits(x,w,k) for k in ("equal","free")}
        out[f"{w:g}"] = dict(floors=lo,bands=bands)
    return out


def reduce(rows):
    cases = {}
    for key,case in rows.items():
        cuts = {}
        for rule,orientation in product(("unrestricted","link"),("equal","free")):
            failures = []
            for gate,settings in case.items():
                if rule not in settings["bands"]:
                    failures.append(gate+"/pair")
                else:
                    for k,v in settings["bands"][rule][orientation].items():
                        if v["excluded"]:
                            failures.append(gate+"/"+k)
            cuts[rule+"/"+orientation] = failures
        cases[key] = cuts
    return dict(primary=rows[PRIMARY],cases=cases,
        x10={k:v["10"]["bands"]["unrestricted"]["equal"]["unconditional/X"] for k,v in rows.items()})
