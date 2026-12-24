"""Separate a shared visibility from fixed analyzer axes and parity offsets."""
import math
import numpy as np
from ..batch import main
from ..pairs import read, rms
from .link import contrast


def apparatus(k,observer,ncal,grid):
    rows = read(k)[0]
    t,y,lo,hi,sim = np.array([[r[key] for r in rows] for key in
                              ("phase_rad","observed","lower","upper","standard")])
    # Infer a pulse convention only from the deposited SIM values.
    # Never use the archive FIT column or a held observation.
    basis = np.column_stack((np.ones(len(t)),np.cos(2*t),np.sin(2*t)))
    c,u,v = np.linalg.lstsq(basis,sim,rcond=None)[0]
    nominal = math.pi/2 if k=="e" else math.pi
    correction = math.remainder(math.atan2(v,u)-nominal,2*math.pi)
    phi = (math.pi/2 if k=="e" else 0.) + (correction if observer in ("phase","both") else 0.)
    offset = float(c) if observer in ("bias","both") else 0.
    # An incoherent fixed-sign fraction consumes |offset| of the counts.
    signal = np.array([(1-abs(offset))*contrast(x-phi,-x,k=="f",grid,2) for x in t])
    train = np.array([r["role"]=="control3" or (ncal==5 and r["role"]=="extra2") for r in rows])
    held = np.array([r["role"]=="held" for r in rows])
    info = dict(offset=offset,phi=phi,sim_offset=float(c),sim_correction=correction,
                sim_amplitude=math.hypot(u,v))
    return dict(t=t,y=y,lo=lo,hi=hi,sim=sim,train=train,held=held,h=signal,info=info)


def fit(data,train_on,score_on,weight):
    def stack(k):
        a = data[k]
        i = a["train"]
        return np.array([a["y"][i]-a["info"]["offset"],a["h"][i],a["lo"][i],a["hi"][i]])
    y,h,lo,hi = np.concatenate([stack(k) for k in train_on],axis=1)
    w = 1/((lo+hi)/2)**2 if weight=="precision" else np.ones(len(y))
    ratio = (w*h)/np.dot(w,h*h)
    g = float(ratio@y)
    gain = float(np.clip(g,0,1))
    # Exact interval of this clipped estimator over the independent control box.
    radius_lo = np.maximum(0,ratio)@lo + np.maximum(0,-ratio)@hi
    radius_hi = np.maximum(0,ratio)@hi + np.maximum(0,-ratio)@lo
    start,stop = np.clip([g-2*radius_lo,g+2*radius_hi],0,1)
    held = {}
    for k in score_on:
        r = data[k]
        i = r["held"]
        a,b = r["info"]["offset"],r["h"][i]
        targ = r["y"][i]
        pred = a+b*gain
        sim = r["sim"][i]
        mn = a+np.minimum(start*b,stop*b)
        mx = a+np.maximum(start*b,stop*b)
        outside = (mn>targ+2*r["hi"][i]) | (mx<targ-2*r["lo"][i])
        held[k] = dict(phase=r["t"][i].tolist(),predicted=pred.tolist(),observed=targ.tolist(),
                       residual=(pred-targ).tolist(),rms=rms(pred-targ),
                       sim_residual=(sim-targ).tolist(),sim_rms=rms(sim-targ),
                       disjoint_indices=np.flatnonzero(outside).tolist())
    return dict(gain=gain,raw=g,control_box=[float(start),float(stop)],held=held)


def run(observer,count,grid,weight):
    data = {k:apparatus(k,observer,int(count),int(grid)) for k in "ef"}
    return dict(observer={k:r["info"] for k,r in data.items()},
                e_to_f=fit(data,"e","f",weight),f_to_e=fit(data,"f","e",weight),
                joint=fit(data,"ef","ef",weight),own_e=fit(data,"e","e",weight),
                own_f=fit(data,"f","f",weight))


def reduce(data):
    def brief(r):
        return {key:dict(gain=v["gain"],box=v["control_box"],
                         rms={p:w["rms"] for p,w in v["held"].items()},
                         disjoint={p:len(w["disjoint_indices"]) for p,w in v["held"].items()})
                for key,v in r.items() if key!="observer"}
    primary = data["none","3","0","flat"]
    if abs(primary["e_to_f"]["held"]["f"]["rms"]-.25314927)>1e-6:
        raise ValueError("Original transfer changed")
    return dict(controls=primary,adjusted=data["both","3","0","flat"],
                grid={"/".join(k):brief(v) for k,v in sorted(data.items())})


if __name__=="__main__":
    main(run,reduce)
