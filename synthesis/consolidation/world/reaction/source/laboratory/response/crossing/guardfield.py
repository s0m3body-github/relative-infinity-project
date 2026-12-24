"""Bound the disputed upper shift jointly with all other direct phase controls."""
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from . import common as c, bias as b, probe

FILES = ("guardfield.py","test_guardfield.py","guardfield.md","probe.py",
         "probe_results.json","bias.py","bias_results.json","launch.py","launch_results.json",
         "steer.py","cloud.py")
PARTS = ["tests",*(str(i) for i in probe.ANGLES),"tips"]
TARGET = 16  # height 5, upper, in 18 directly pooled channels


@lru_cache(None)
def source():
    n = 20
    u,w = leggauss(n)
    e,s = leggauss(16)
    r = .073+.005*u
    a = np.deg2rad((np.arange(-82.5,85,5)[:,None]+2.5*e).ravel())
    weights = np.einsum("i,j,k->ijk",r*w,np.tile(s,34),w)
    x = np.broadcast_to(np.outer(r,np.cos(a))[:,:,None],weights.shape)
    y = np.broadcast_to(np.outer(r,np.sin(a))[:,:,None],weights.shape)
    z = np.broadcast_to(.015*u,weights.shape)
    return np.column_stack((x.ravel(),y.ravel(),z.ravel())),weights.ravel()/weights.sum()


def tensor(pos):
    v,w = source()
    d = pos-v
    q = np.sum(d*d,axis=1)
    return (d.T*(3*w/q**2.5))@d-np.eye(3)*np.sum(w/q**1.5)


@lru_cache(None)
def axis():
    rows = []
    for i in range(6):
        for j in range(3):
            segments = []
            for h,u,v,w in b.arcs("base",i,j):
                t = np.linspace(u,v,1+max(1,int(np.ceil((v-u)/.01))))
                segments.extend((h,s,e,w) for s,e in zip(t,t[1:]))
            z,w = b.nodes(np.array(segments),12)
            h = b.field(z,"fine")
            rows.append((b.UNIT*82*w@h[:,2],b.UNIT*np.einsum("i,ijk,ijl->kl",w,h,h)))
    return tuple(np.stack(x) for x in zip(*rows))


def bands(wide):
    scale = np.tile(c.SCALE,6)
    def direct(x):
        return x.reshape(6,4)[:,:3].ravel()
    mid = (direct(c.Y)-c.BASE.ravel())/scale
    edge = 2*direct(np.hypot(c.SE,c.POS))/scale
    lo,hi = mid-edge,mid+edge
    lo[~direct(c.PRIORITY)] = -np.inf
    hi[~direct(c.PRIORITY)] = np.inf
    if wide:
        lo[::3] = np.maximum(lo[::3],-.003)
        hi[::3] = np.minimum(hi[::3],.003)
    return lo,hi


def bound(a,q,lo,hi):
    # For any multiplier y, -g_target = y·g + remainder. Bound the
    # remainder on the Euclidean unit ball. Project onto one control at a time.
    linear,square = -a[TARGET],-q[TARGET]
    best = dict(cap=float(np.linalg.norm(linear)+max(0.,np.linalg.eigvalsh(square)[-1])),
                control=None,weight=0.)
    for j in range(18):
        if j==TARGET or not np.isfinite(hi[j]) or not np.any(a[j]):
            continue
        y = float((a[j]@linear)/(a[j]@a[j]))
        upper = max(y*hi[j],y*lo[j])+np.linalg.norm(linear-y*a[j])
        upper += max(0.,np.linalg.eigvalsh(square-y*q[j])[-1])
        if upper<best["cap"]:
            best = dict(cap=float(upper),control=j,weight=y)
    return best


def screen(m):
    u = np.linalg.inv(m)
    linear,square = axis()
    a = linear@u
    q = u.T@square@u
    isolated = float(np.linalg.norm(a[TARGET])+np.linalg.norm(q[TARGET],2))
    joint = bound(a,q,*bands(False))
    limited = bound(a,q,*bands(True))
    return dict(single=isolated,joint=joint["cap"],limited=limited["cap"],
                proof=joint,strict_proof=limited)


def trial(tag):
    if tag=="tests":
        return c.tests("guardfield")
    rows = []
    for side,x in probe.locations(tag):
        low,high = screen(probe.instrument(x,"fine")),screen(tensor(x))
        change = max(abs(low[k]-high[k]) for k in ("single","joint","limited"))
        rows.append(dict(side=side,location=x.tolist(),change=change,**high))
    return dict(records=rows)


def reduce(rows):
    test = rows.pop("tests")
    vals = [q for row in rows.values() for q in row["records"]]
    need = float(-bands(False)[1][TARGET])
    def summary(data):
        return dict(total=len(data),change=max(v["change"] for v in data),
            remaining={k:sum(v[k]>=need for v in data) for k in ("single","joint","limited")},
            worst={k:max(data,key=lambda q:q[k]) for k in ("single","joint","limited")})
    return dict(tests=test,need=need,overall=summary(vals),
        branches={tag:summary([q for q in vals if q["side"]==tag])
                  for tag in ("inner","outer","face","end")},
        difficult=[q for q in vals if q["single"]>=need],
        flags=[str(q["location"]) for q in vals if q["change"]>1.e-6])


if __name__=="__main__":
    c.dispatch("world-field-check",PARTS,FILES,trial,reduce)
