"""Stationary nodes and response series along fixed directions."""
from math import factorial
from functools import lru_cache
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from rip_queue.data import sha
from . import scheduled, moment_response as m

KSTAR = .570295894584
SLOPE = .2659597554
RAYS = dict(static=0.,target=SLOPE,lower=.24,upper=.29,null=1.)


def J(a):
    x = a+1.e-20j
    z = (x**4/24-np.pi**2*x**2/12+7*np.pi**4/360)/np.sin(x)**3
    return float(z.imag/(16.e-20*np.cos(a)))


def static_gap(k):
    return m.form(.85,k)-m.form(.60,k)


@lru_cache(None)
def root():
    return m.p.brentq(lambda a:m.K(a)-m.K(.60),1.,1.4,xtol=5.e-15)


def direct(g,s,j,k,nu):
    P,H,R,c = m.system(g,s,j)
    y = lu_solve(lu_factor(P-nu**2*H),R@np.cos(g.x*k))
    return float(c*y[2*g.n])


def static(L,order,k):
    g = m.p.Grid(L,order)
    s = g.solve(m.p.BASE,0.)
    def values(q):
        return np.array([direct(g,s,j,q,0.) for j in (0,1)])
    calc = values(k)
    exact = np.array([m.form(a,k) for a in m.p.BASE])
    def eq(h):
        return g.solve(m.p.BASE,0.,offset=h*np.cos(k*g.x)).w/s.w
    a,b = [(eq(h)-eq(-h))/(2*h) for h in (.001,.0005)]
    extrap = (4*b-a)/3
    ans = dict(k=k,clock=calc.tolist(),exact=exact.tolist(),delta=float(calc[1]-calc[0]),
        predicted=static_gap(k),form_change=float(np.max(abs(calc-exact))),
        nonlinear=extrap.tolist(),offset_change=float(np.max(abs(calc-extrap))))
    if k==KSTAR:
        kw = m.p.brentq(lambda q:float(np.diff(values(q))[0]),.5,.6,xtol=3.e-15)
        ans.update(root=kw,period=2*np.pi/kw,common=float(values(kw)[0]))
    return ans


def ray(pair,L,order,k):
    angles = (.6,root()) if pair=="refined" else m.PAIRS[pair]
    g = m.p.Grid(L,order)
    s = g.solve(angles,0.)
    rays = dict(RAYS)
    if pair=="refined":
        c4 = [m.bare(g,s,j,0.)[1][3] for j in (0,1)]
        rays["derived"] = float(np.sqrt((J(angles[1])-J(angles[0]))/(c4[1]-c4[0])))
    out = dict(k=k,angles=angles,deltaK=m.K(angles[1])-m.K(.6),
               spatial4=J(angles[1])-J(.6))
    paths = {tag:[] for tag in rays}
    for j in (0,1):
        P,H,R,gain = m.system(g,s,j)
        lu = lu_factor(P)
        vectors = [R@((-1)**i*g.x**(2*i)/factorial(2*i)) for i in range(5)]
        B = R@np.cos(k*g.x)
        for tag,r in rays.items():
            coef = []
            y = np.zeros(len(P))
            for vec in vectors:
                y = lu_solve(lu,vec+r*r*(H@y))
                coef.append(gain*y[2*g.n])
            A = P-(k*r)**2*H
            z = lu_solve(lu_factor(A),B)
            paths[tag].append((float(gain*z[2*g.n]),np.array(coef),
                              float(abs(z[-1])),float(np.max(abs(A@z-B)))))
    for name,(u,v) in paths.items():
        b = v[1]-u[1]
        delta = v[0]-u[0]
        out[name] = dict(slope=rays[name],delta=delta,c0=b[0],c2=b[1],c4=b[2],c6=b[3],c8=b[4],
            series=float(np.polynomial.polynomial.polyval(k*k,b)),
            gauge=max(u[2],v[2]),residual=max(u[3],v[3]))
    return out


def trial(key):
    pair,L,val = key.split("_")
    k = float(val)
    def compute(order):
        if pair=="cross":
            return static(int(L),order,k)
        return ray(pair,int(L),order,k)
    return dict(coarse=compute(144),fine=compute(208))


def reduce(rows,flags):
    panels = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        pair,L,val = key.split("_")
        a,b = v["coarse"],v["fine"]
        label = pair+"_"+L
        panel = panels.setdefault(label,{})
        if pair=="cross":
            panel[val] = dict(**b,change=abs(a["delta"]-b["delta"]))
            if max(b["form_change"],b["offset_change"])>1.e-7:
                flags.append(key+" static")
            continue
        row = panel[val] = dict(k=b["k"],angle=b["angles"][1],deltaK=b["deltaK"],J=b["spatial4"])
        for tag in list(RAYS)+(["derived"] if pair=="refined" else []):
            z = b[tag]
            change = abs(z["delta"]-a[tag]["delta"])
            row[tag] = dict(**z,change=change,change6=abs(z["c6"]-a[tag]["c6"]),
                resolved=bool(abs(z["delta"])>4*max(change,1.e-13)))
            if max(z["gauge"],z["residual"])>1.e-8:
                flags.append(key+" "+tag)
    for name,panel in panels.items():
        if name.startswith("cross"):
            continue
        for row in panel.values():
            for prev in panel.values():
                if prev["k"]*2!=row["k"]:
                    continue
                for tag,item in row.items():
                    if isinstance(item,dict) and item["resolved"] and prev[tag]["resolved"]:
                        item["suppression"] = item["delta"]/prev[tag]["delta"]
    return dict(panels=panels)


if __name__=="__main__":
    scheduled.study("directions","clock_directions",{**m.f.SOURCES,
        **{k:sha(scheduled.AREA/k) for k in ("extended_forecast.md","moment_response.py")}},trial,reduce)
