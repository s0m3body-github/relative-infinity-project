"""One launch history and magnetization on all nine Stanford triples."""
from functools import lru_cache
from itertools import product
import json

import numpy as np
from scipy.interpolate import CubicSpline
from . import common as c, bias as b, tolerance as t, jointfield as j, steer, launch as l

p = c.p
FILES = ("cobias.py","test_cobias.py","cobias.md","guardfield.py","guardfield_results.json",
         "jointfield.py","probe.py","bias.py","tolerance.py","tolerance_results.json",
         "launch.py","launch_results.json","steer.py","cloud.py")
PARTS = ["tests",*(f"{key}_{m}" for key,m in product(t.PARTS[2:],t.MESH))]
GATES = ("centre","axis","probes","both")
HISTORY = json.loads((c.HERE/"tolerance_results.json").read_bytes())["limits"]


@lru_cache(None)
def monitors(name,mesh):
    points = b.field(np.linspace(-.09,.09,19),mesh)/.1
    if name=="centre":
        return points[9:10]
    if name=="axis":
        return points
    probes = b.probes(mesh)
    return probes if name=="probes" else np.concatenate((points,probes))


@lru_cache(None)
def transform(mesh):
    grid = np.arange(-7.,.5,t.MESH[mesh][1])
    return CubicSpline(grid,b.field(grid,mesh),extrapolate=False)


def response(delays,d,base,mesh):
    time,w,a,_,_ = steer.flight("nominal",d,"mid",t.MESH[mesh][0])
    offset = delays[:,None]-p.APEX_DELAY
    peak = p.T+p.APEX_DELAY-26*p.RECOIL/p.GRAVITY
    assert min(delays)>26*p.RECOIL/p.GRAVITY
    z = a+(p.GRAVITY*offset*(time-peak-offset/2))[:,None,None,:]
    field = transform(mesh)
    kernel = steer.bp.return_phases.axis_potential
    u = kernel(z)-kernel(z-base)
    phase = (u[:,:,0]-u[:,:,1])@w*c.SCALE
    dt = w/(-steer.bp.return_phases.MASS_PHASE)
    first,second = [],[]
    for x in z.reshape(18,2,-1):
        m = field(np.concatenate((x,x-base)).ravel())
        weights = np.outer([1,-1,-1,1],dt).ravel()
        first.append(b.UNIT*82*weights@m[:,2])
        second.append(b.UNIT*np.einsum("i,ijk,ijl->kl",weights,m,m))
    return phase,np.array(first),np.array(second)


def build(base,linear,square,sensors):
    # Every feasible field has mean squared normalized probe reading <= 1.
    # Rotate and scale that ellipsoid to the unit ball, then enforce each sensor.
    _,s,r = np.linalg.svd(sensors.reshape(-1,3),full_matrices=False)
    convert = r.T/s*np.sqrt(len(sensors))
    a,q = linear@convert,convert.T@square@convert
    def extend(x):
        y = x.reshape(6,3,-1)*c.SCALE[None,:,None]
        y = np.concatenate((y,y[:,:1]-.5*(y[:,1:2]+y[:,2:3])),axis=1)
        return (y.reshape(24,-1)/np.hypot(c.SE,c.POS)[:,None])[c.PRIORITY]
    cap = sensors@convert
    z = np.r_[c.pulls(base)[c.PRIORITY],np.zeros(len(sensors))]
    A = np.vstack((extend(a),np.zeros((len(sensors),3))))
    Q = np.vstack((extend(q).reshape(-1,3,3),2*cap.transpose(0,2,1)@cap))
    return (z,A,Q),convert


def run(key,kind,mesh):
    brake,kick = (int(k)*1.e-6 for k in key.split("_"))
    step,r = l.lattice(kind)
    flight = HISTORY[kind]["time"]+t.X*step*r/p.GRAVITY
    delays = l.delay(flight,brake,0.)
    dist = l.distance("flight",brake,0.)
    phase,a,q = response(delays,kick,dist,mesh)
    check,_ = l.paths(delays,kick,dist,80)
    np.testing.assert_allclose(phase,check,rtol=0.,atol=2.e-8)
    base = c.score(phase)
    out = {}
    for name in GATES:
        sensors = monitors(name,mesh)
        model,convert = build(phase,a,q,sensors)
        result = j.cover(model,limit=60000)
        if result["verdict"]=="example":
            x = convert@np.array(result["point"])
            shift = (a@x+x@q@x).reshape(6,3)
            score = c.score(phase+shift*c.SCALE)
            assert not score["lost"] and max(np.linalg.norm(sensors@x,axis=1))<1.
            result.update(moment=x.tolist(),score=score,
                   peak_axis=float(max(np.linalg.norm(monitors("axis",mesh)@x,axis=1))*.1),
                   probes=np.linalg.norm(monitors("probes",mesh)@x,axis=1).tolist(),
                   wide=float(max(abs(shift[:,0]))))
        out[name] = result
    return dict(base=base["worst"],dist=dist,upper=base["pull"][21],minus=base["pull"][9],
                readings=out,phase=phase.tolist(),linear=a.tolist(),square=q.tolist())


def trial(k):
    if k=="tests":
        return c.tests("cobias","simulator.test_clock_and_fall","simulator.test_log_exchange_parity")
    key,mesh = k.rsplit("_",1)
    return {name:run(key,name,mesh) for name in t.MODES}


def reduce(rows):
    test = rows.pop("tests")
    flags,changes,summary = [],[],{}
    for kind in t.MODES:
        for name in GATES:
            groups = {}
            worst = float("inf")
            for key in t.PARTS[2:]:
                lo,hi = [rows[key+"_"+m][kind] for m in t.MESH]
                a,h = [y["readings"][name] for y in (lo,hi)]
                groups.setdefault(h["verdict"],[]).append(key)
                if h["verdict"]!=a["verdict"] or h["verdict"]=="open":
                    flags.append([kind,name,key,a["verdict"],h["verdict"]])
                model,r = build(np.array(hi["phase"]),np.array(hi["linear"]),
                                np.array(hi["square"]),monitors(name,"fine"))
                old,r0 = build(np.array(lo["phase"]),np.array(lo["linear"]),
                               np.array(lo["square"]),monitors(name,"low"))
                # Compare the same physical magnetization throughout the fine ball.
                transform_old = np.linalg.solve(r0,r)
                e = abs(model[0]-old[0])+np.linalg.norm(model[1]-old[1]@transform_old,axis=1)
                e += np.linalg.norm(model[2]-transform_old.T@old[2]@transform_old,ord=2,axis=(1,2))
                changes.append(float(max(e)))
                if max(e)>1.e-4:
                    flags.append([kind,name,key,"mesh",float(max(e))])
                score = h.get("worst",h.get("lower",1.e6))
                if score<worst:
                    worst = score
                    entry = dict(key=key,distance=hi["dist"],base=hi["base"],upper=hi["upper"],
                                 minus=hi["minus"],result=h)
            summary[kind+"/"+name] = dict(groups=groups,example=entry)
    return dict(tests=test,flags=flags,max_change=max(changes),summary=summary)


if __name__=="__main__":
    c.dispatch("world-flight-field",PARTS,FILES,trial,reduce)
