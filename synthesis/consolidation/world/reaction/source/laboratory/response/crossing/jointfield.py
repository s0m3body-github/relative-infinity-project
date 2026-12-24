"""Cover the single-probe unit ball with signed tests on one common field."""
import json
import numpy as np
from . import common as c, bias as b, probe, guardfield as g

FILES = ("jointfield.py","test_jointfield.py","jointfield.md","guardfield.py","probe.py",
         "guardfield_results.json","bias.py","launch.py","cloud.py","steer.py")
OLD = json.loads((c.HERE/"guardfield_results.json").read_bytes())
POINTS = OLD["difficult"]
PARTS = ["tests",*(f"{i}_{m}" for i in range(len(POINTS)) for m in ("old","new"))]


def conditions(m,wide):
    # Rotate the probe unit ball into principal coordinates of the sensor.
    _,s,r = np.linalg.svd(m)
    convert = r.T/s
    linear,square = g.axis()
    a = linear@convert
    q = convert.T@square@convert
    # The field is fixed at a height, including at the repeated runs. Under
    # this hypothesis the same phase change enters every within-run subtraction.
    def extend(x):
        z = x.reshape(6,3,-1)*c.SCALE[None,:,None]
        z = np.concatenate((z,z[:,:1]-.5*(z[:,1:2]+z[:,2:3])),axis=1)
        z = z.reshape(24,-1)/np.hypot(c.SE,c.POS)[:,None]
        return z[c.PRIORITY]
    z = c.pulls(c.BASE)[c.PRIORITY]
    A,Q = extend(a),extend(q).reshape(-1,3,3)
    if wide:
        z = np.r_[z,np.zeros(6)]
        A = np.vstack((A,a[::3]*(2/.003)))
        Q = np.vstack((Q,q[::3]*(2/.003)))
    return (z,A,Q),convert


def values(model,x):
    z,a,q = model
    return z+x@a.T+np.einsum("ni,kij,nj->nk",x,q,x)


def enclosure(model,x,r):
    z,a,q = model
    slope = a+2*np.einsum("kij,nj->nki",q,x)
    width = np.einsum("nki,ni->nk",abs(slope),r)+np.einsum("ni,kij,nj->nk",r,abs(q),r)
    return values(model,x),width


def cover(model,limit=250000):
    x,r = np.zeros((1,3)),np.ones((1,3))
    total,steps = 0,0
    worst = float("inf")
    _,a,q = model
    scale = np.max(abs(a)+2*abs(q).sum(2),axis=0)
    while len(x):
        total += len(x)
        if total>limit or steps>58:
            return dict(verdict="open",boxes=total,level=steps,remaining=len(x))
        steps += 1
        keep = (np.maximum(abs(x)-r,0.)**2).sum(1)<=1.+1.e-12
        x,r = x[keep],r[keep]
        if not len(x):
            break
        central,width = enclosure(model,x,r)
        lower = (abs(central)-width).max(1)
        keep = lower<=2.+1.e-7
        if np.any(~keep):
            worst = min(worst,float(lower[~keep].min()))
        feasible = ((x*x).sum(1)<1.-1.e-10)&(abs(central).max(1)<2.-1.e-7)
        if feasible.any():
            i = np.flatnonzero(feasible)[0]
            return dict(verdict="example",boxes=total,level=steps,point=x[i].tolist(),
                        worst=float(abs(central[i]).max()))
        x,r = x[keep],r[keep]
        k = (scale*r).argmax(1)
        d = np.zeros_like(x)
        index = np.arange(len(x)),k
        r[index] *= .5
        d[index] = r[index]
        x,r = np.vstack((x+d,x-d)),np.vstack((r,r))
    return dict(verdict="excluded",boxes=total,level=steps,lower=worst)


def trial(key):
    if key=="tests":
        return c.tests("jointfield")
    idx,mesh = key.split("_")
    pos = np.array(POINTS[int(idx)]["location"])
    m = g.tensor(pos) if mesh=="new" else probe.instrument(pos,"fine")
    out = dict(location=pos.tolist())
    for name in ("joint","limited"):
        model,convert = conditions(m,name=="limited")
        result = cover(model)
        if result["verdict"]=="example":
            x = convert@np.array(result["point"])
            a,q = g.axis()
            angle = (a@x+x@q@x).reshape(6,3)
            score = c.score(c.BASE+angle*c.SCALE)
            assert not score["lost"] and np.linalg.norm(m@x)<1.
            peak = float(max(abs(angle[:,0])))
            if name=="limited":
                assert peak<.003
            z = np.linspace(-6.,.2,6201)
            other = np.linalg.norm(b.probes("fine")@x,axis=1)
            result.update(moment=x.tolist(),score=score,wide=peak,
                  probe=float(np.linalg.norm(m@x)),other=other.tolist(),
                  axial=float(np.linalg.norm(b.field(z,"fine")@x,axis=1).max()))
        out[name] = result
    return out


def reduce(rows):
    test = rows.pop("tests")
    flags,summary = [],{}
    for name in ("joint","limited"):
        groups = {}
        for i in range(len(POINTS)):
            old,new = [rows[f"{i}_{m}"][name]["verdict"] for m in ("old","new")]
            if old!=new or new=="open":
                flags.append([i,name,old,new])
            groups.setdefault(new,[]).append(i)
        summary[name] = groups
    return dict(tests=test,flags=flags,summary=summary,records=rows)


if __name__=="__main__":
    c.dispatch("world-field-ball",PARTS,FILES,trial,reduce)
