"""What can one field-magnitude reading imply for arbitrary uniform magnetization?"""
from itertools import product
from functools import lru_cache
import json

import numpy as np
from numpy.polynomial.legendre import leggauss
from . import common as c, bias as b

FILES = ("probe.py","test_probe.py","probe.md","bias.py","bias_results.json",
         "launch_results.json","launch.py","cloud.py","steer.py")
PHASE = {"base":5,"flight":5,"ramp":2}
ANGLES = range(-85,86,5)
PARTS = ["tests",*(f"{a}_{m}" for a,m in product([*ANGLES,"tips"],b.MESH))]
p = c.p


def locations(tag):
    def point(r,z,theta,y=0.):
        a = np.deg2rad(theta)
        return np.array([r*np.cos(a)-y*np.sin(a),r*np.sin(a)+y*np.cos(a),z])
    if tag=="tips":
        for sign,r,z in product((-1,1),np.linspace(.068,.078,5),np.linspace(-.015,.015,7)):
            yield "end",point(r,z,sign*85,sign*.01)
    else:
        for z in np.linspace(-.015,.015,7):
            yield "inner",point(.058,z,int(tag))
            yield "outer",point(.088,z,int(tag))
        for r in np.linspace(.068,.078,5):
            for sign in (-1,1):
                yield "face",point(r,sign*.025,int(tag))


@lru_cache(None)
def source(mesh):
    # Independent angular panels instead of one quadrature over the whole arc.
    n,nt = (8,10) if mesh=="low" else (14,16)
    u,w = leggauss(n)
    e,s = leggauss(nt)
    r = .073+.005*u
    a = np.deg2rad((np.arange(-80,81,10)[:,None]+5*e).ravel())
    weights = np.einsum("i,j,k->ijk",r*w,np.tile(s,17),w).ravel()
    x = np.broadcast_to(np.outer(r,np.cos(a))[:,:,None],(n,len(a),n))
    y = np.broadcast_to(np.outer(r,np.sin(a))[:,:,None],x.shape)
    z = np.broadcast_to(.015*u,x.shape)
    return np.column_stack((x.ravel(),y.ravel(),z.ravel())),weights/weights.sum()


def instrument(pos,mesh):
    v,w = source(mesh)
    d = pos-v
    q = np.sum(d*d,axis=1)
    return (d.T*(3*w/q**2.5))@d-np.eye(3)*np.sum(w/q**1.5)


@lru_cache(None)
def response(name,mesh):
    a = b.arcs(name,PHASE[name],1)
    segments = []
    for h,u,v,w in a:
        t = np.linspace(u,v,1+max(1,int(np.ceil((v-u)/.01))))
        segments.extend((h,s,e,w) for s,e in zip(t,t[1:]))
    z,w = b.nodes(np.array(segments),8 if mesh=="low" else 12)
    d = b.field(z,mesh)
    return (np.einsum("i,ijk->jk",w,d), np.einsum("i,ijk,ijl->kl",w,d,d),
            np.einsum("i,ij->j",w*z,d[:,2]))


def bound(m,a,q,h):
    u = np.linalg.inv(m)
    y = a@u
    quadratic = np.linalg.norm(u.T@q@u,2)
    return {k:float(b.UNIT*(v+quadratic)) for k,v in (
        ("vertical",82*np.linalg.norm(y[2])),("free",82*np.linalg.norm(y,2)),
        ("gradient",np.linalg.norm(82*y[2]-.82*h@u)))}


def trial(key):
    if key=="tests":
        return c.tests("probe")
    tag,mesh = key.split("_")
    rows = []
    for side,pos in locations(tag):
        m = instrument(pos,mesh)
        rows.append(dict(side=side,location=pos.tolist(),condition=float(np.linalg.cond(m)),
            caps={name:bound(m,*response(name,mesh)) for name in PHASE}))
    return dict(records=rows)


def reduce(rows):
    test = rows.pop("tests")
    old = json.loads((c.HERE/"bias_results.json").read_bytes())["results"]
    out,flags = {},[]
    for name,i in PHASE.items():
        index = 4*i+1
        req = float((abs(old[name]["fine"]["base"]["residual"][index])
                     -2*np.hypot(c.SE[index],c.POS[index]))/13)
        assert req>0
        data = []
        for tag in [*ANGLES,"tips"]:
            low,high = [rows[f"{tag}_{mesh}"]["records"] for mesh in b.MESH]
            for a,d in zip(low,high,strict=True):
                assert a["location"]==d["location"]
                change = max(abs(a["caps"][name][k]-y) for k,y in d["caps"][name].items())
                data.append(dict(location=a["location"],side=a["side"],change=change,
                    condition=d["condition"],coarse=a["caps"][name],**d["caps"][name]))
        def group(vals):
            return dict(size=len(vals),change=max(r["change"] for r in vals),
                worst={k:max(vals,key=lambda v:v[k]) for k in ("vertical","free","gradient")},
                possible={k:sum(r[k]>=req for r in vals) for k in ("vertical","free","gradient")})
        out[name] = dict(need=req,overall=group(data),regions={
            k:group([r for r in data if r["side"]==k]) for k in ("inner","outer","face","end")})
        if out[name]["overall"]["change"]>1.e-6:
            flags.append(name)
    return dict(tests=test,results=out,flags=flags)


if __name__=="__main__":
    c.dispatch("world-probe-field",PARTS,FILES,trial,reduce)
