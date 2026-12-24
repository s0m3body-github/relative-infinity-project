"""Cross the two frozen radius candidates with a third clocked pulsar and GW170817."""
from decimal import Decimal,localcontext
from functools import lru_cache
import json
from math import sqrt,pi
from pathlib import Path
import sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import material as m

HERE = Path(__file__).parent
ARCHIVE = json.loads((HERE/"curves.json").read_text())
D = json.loads((HERE/"held.json").read_text())
GW = D["gw"]
PSR = D["pulsar"]


def archive():
    return dict(**m.archive(),curves=sha(HERE/"curves.json"),held=sha(HERE/"held.json"),
                transfer=sha(Path(__file__)))


def gas(name):
    k,gate,speed = ARCHIVE[name]["label"].split("/")
    material = m.Material(float(k)) if gate=="none" else m.Material(float(k),float(gate),m.SLOPES[speed])
    material.name = name
    return material


def masses(q,chirp):
    a = chirp*(1+q)**.2/q**.6
    return a,a*q


def binary(a,b,u,v):
    return 16*((a+12*b)*a**4*u+(b+12*a)*b**4*v)/(13*(a+b)**5)


def love(c,y):
    # Corrected Hinderer eq. 23. Preserve the cancellation for the Newtonian test.
    with localcontext() as ctx:
        ctx.prec = 55
        c,y = Decimal(str(c)),Decimal(str(y))
        s = 1-2*c
        A = s*s*(2-y+2*c*(y-1))
        B = 2*c*(6-3*y+3*c*(5*y-8))+4*c**3*(13-11*y+c*(3*y-2)+2*c*c*(1+y))
        return float(8*c**5*A/(5*(B+3*A*s.ln())))


def find(mat,target,axis,spin=0.):
    # Use saved ascending brackets only. Inaccurate and super-Kepler fits
    # remain separately visible and cannot earn a radius success.
    source = ARCHIVE[mat.name][axis]
    top = source["upper"]
    curve = [tuple(row) for row in source["curve"] if row[0]<top["h"]]
    curve.append((top["h"],top["mass"],top["km"]))
    def read(base):
        return m.rotate(base,spin) if spin else base
    @lru_cache(None)
    def star(h):
        return m.star(mat,h,axis)
    last = None
    for h,mass,km in curve:
        row = read(dict(mass=mass,km=km))
        if row and last and last[1]<=target<=row["mass"]:
            z = brentq(lambda a:read(star(a))["mass"]-target,last[0],h,xtol=5.e-10)
            r = read(star(z))
            return dict(base=star(z),mass=r["mass"],km=r["km"],window=r.get("in_window",True))
        last = (h,row["mass"]) if row else None
    return None


def tide(mat,H,axis):
    # This entire nonspherical response is the standard GR tidal assumption.
    # Work in units of central energy density and L^2=1/(4 pi e_c).
    center,pc,_ = mat.at(H)
    length = m.eos.C/sqrt(4*pi*m.eos.G*m.RHO*center)
    direct = axis=="count"
    def rhs(r,state):
        mu,h,v,z = state
        e,p,sound = mat.at(h)
        e,p = e/center,p/center
        q = 1-2*mu/r
        g = (mu/r**2+r*p)/q
        F = (1+r*r*(p-e))/q
        compress = (e+p)/sound if sound>0 else 0.
        Q = (r*r*(5*e+9*p+compress)-6)/q-4*(r*g)**2
        # Direct equation for H_metric/r^2 and r times its derivative, or
        # a Riccati equation for r times the logarithmic derivative of H_metric.
        if direct:
            a,b = z/r,-((4+F)*z+(4+2*F+Q)*v)/r
        else:
            a,b = -(v*v+F*v+Q)/r,0.
        return r*r*e,-g,a,b
    def end(r,w):
        return w[1]
    end.terminal = True
    end.direction = -1
    r0 = 2.e-6 if direct else 7.e-6
    state = (r0**3/3,H-.5*(1/3+pc/center)*r0*r0,1. if direct else 2.,0.)
    sol = solve_ivp(rhs,(r0,20.),state,events=end,method="DOP853" if direct else "RK45",
                    rtol=2.e-10 if direct else 6.e-10,atol=2.e-13,max_step=.025 if direct else .015)
    if not sol.success or not len(sol.t_events[0]):
        raise ArithmeticError("missing tidal surface")
    r = float(sol.t[-1])
    mu,_,v,z = map(float,sol.y[:,-1])
    y = 2+z/v if direct else v
    c = mu/r
    k = love(c,y)
    return {"mass":mu*length/m.eos.SUN,"km":r*length/1000,"k2":k,"y":y,"lambda":2*k/(3*c**5)}


def run(name,axis,chirp=None,ratio=None):
    mat = gas(name)
    params = dict(name=name,axis=axis)
    rows = []
    data = {}
    if chirp is None:
        for mass in PSR["masses"]:
            cases = {}
            for mode,spin in (("spin",PSR["spin"]),("static",0.)):
                row = find(mat,mass,axis,spin)
                if row:
                    row["error"] = [m.distance(row["km"],v) for v in PSR["intervals"]]
                    row["radial"] = m.radial(mat,row["base"],560 if axis=="count" else 960)
                cases[mode] = row
            rows.append(dict(target=mass,**cases))
    else:
        params.update(chirp=chirp,ratio=ratio)
        a,b = masses(float(ratio),float(chirp))
        for mass in (a,b):
            if a==b and rows:
                rows.append(rows[0])
                continue
            row = find(mat,mass,axis)
            if row:
                response = tide(mat,row["base"]["h"],axis)
                row["response"] = response
                row["residual"] = max(abs(response["mass"]/mass-1),abs(response["km"]/row["km"]-1))
            rows.append(row)
        if all(rows):
            value = binary(a,b,*(row["response"]["lambda"] for row in rows))
            data = dict(effective=value,signed=value-GW["median"],hpd=m.distance(value,GW["low_spin_hpd"]),
                        central=m.distance(value,GW["low_spin_central"]))
    return dict(parameters=params,inputs=archive(),rows=rows,**data)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
