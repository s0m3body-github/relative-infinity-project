"""One cold material per pair of pulsars. Radius and spin are in km and Hz."""
from functools import lru_cache
import json
from math import exp, expm1, log1p, pi, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import shell as s

eos = s.eos
DATA = Path(__file__).with_name("data.json")
INPUT = json.loads(DATA.read_text())
AXES = ("count","areal")
RHO = eos.scale("free")[1]
CONSTANT = ("0","0.125","0.25","0.375","0.5","0.625","0.75","0.875","1","1.125","1.25","1.375",
            "1.5","1.625","1.75","1.875","2","2.25","2.5","2.75","3","4","8","16")
BASE = ("0","0.125","0.25","0.375","0.5","0.75","1")
GATE = ("0.30","0.34","0.38","0.42","0.46","0.50","0.54","0.58")
SPEED = ("third","half","threequarters","unit")
SLOPES = dict(zip(SPEED,(1/3,.5,.75,1.),strict=True))


class Material:
    def __init__(self,k,x=0.,speed=0.):
        self.k,self.speed = k,speed
        self.threshold = self.h(x) if x else float("inf")
        if x:
            self.et,self.pt,_ = self.low(x)

    def h(self,x):
        return log1p(x*x/(sqrt(1+x*x)+1)+self.k*x**3)

    def low(self,x):
        e,p = eos.gas("free",x)
        g = self.k*x**3
        pair = .5*g*x**3
        a = sqrt(1+x*x)
        return e+pair,p+pair,(x*x/(3*a)+g)/(a+g)

    def at(self,h):
        if h<=0:
            return 0.,0.,0.
        if h>self.threshold:
            c = self.speed
            de = (self.et+self.pt)*expm1((1+1/c)*(h-self.threshold))/(1+c)
            return self.et+de,self.pt+c*de,c
        t = expm1(h)
        x = sqrt(t*(2+t))
        if self.k>0:
            x = min(x,(t/self.k)**(1/3))
            for _ in range(18):
                a = sqrt(1+x*x)
                d = (x*x/(a+1)+self.k*x**3-t)/(x/a+3*self.k*x*x)
                x -= d
                if abs(d)<1.e-14*x:
                    break
            else:
                raise ArithmeticError("chemical potential inversion")
        return self.low(x)


def star(gas,H,axis):
    """Integrate the isotropic count potentials or the areal mass in log enthalpy."""
    e0,p0,_ = gas.at(H)
    length = eos.C*sqrt(H/(4*pi*eos.G*RHO*e0))
    def ep(y):
        e,p,_ = gas.at(H*y)
        return e/e0,p/e0
    if axis=="count":
        # Set the two central potentials to one by rescaling length and time.
        # y = 1 + ln(psi / chi)/H. Mass follows from the areal gradient.
        def ent(a,b):
            return 1+(log1p(H*a)-log1p(H*b))/H
        def rhs(r,w):
            a,b,u,v = w
            P,X = 1+H*a,1+H*b
            e,p = ep(ent(a,b))
            return -u/(2*r*r),v/(2*r*r),r*r*P**5*e,r*r*X*P**4*(e+6*p)
        def end(r,w):
            return ent(w[0],w[1])
        end.terminal = True
        end.direction = -1
        z = 1e-5
        c = 1+6*p0/e0
        start = (-z*z/12,c*z*z/12,z**3/3,c*z**3/3)
        sol = solve_ivp(rhs,(z,160.),start,events=end,method="DOP853",
                        rtol=8e-10,atol=2e-12,max_step=.22)
        if not sol.success or not len(sol.t_events[0]):
            raise ArithmeticError("missing count surface")
        a,b,u,v = sol.y[:,-1]
        r,P = sol.t[-1],1+H*a
        R = r*P**2
        M = H*u*(P-H*u/(2*r))
        # psi_inf and chi_inf allow independent evaluation of the asymptotic
        # clock and the normal derivative of the lapse outside the surface.
        pinf = P-H*u/(2*r)
        xinf = 1+H*b+H*v/(2*r)
        defect = abs(v*pinf/(u*xinf)-1)
    elif axis=="areal":
        # Integrate radius and enclosed mass in sqrt(enthalpy deficit).
        def rhs(z,w):
            r,m = w
            e,p = ep(1-z*z)
            dr = 2*z*(r-2*H*m)*r/(m+r**3*p)
            return dr,r*r*e*dr
        z = 2.e-6
        r = z*sqrt(2/(1/3+p0/e0))
        sol = solve_ivp(rhs,(z,1.),(r,r**3/3),method="RK45",first_step=.1*z,
                        rtol=2e-9,atol=1.e-13,max_step=.05)
        if not sol.success:
            raise ArithmeticError("missing reference surface")
        R,m = sol.y[:,-1]
        M = H*m
        defect = 0.
    else:
        raise ValueError(axis)
    return dict(mass=float(M*length/eos.SUN),km=float(R*length/1000),
                lapse=float(sqrt(1-2*M/R)),h=float(H),vacuum=float(defect))


def poly(x,*a):
    v = 0.
    for c in reversed(a):
        v = x*v+c
    return v


def rotate(row,spin):
    # Konstantinou & Morsink (2022), equations 1,3,4, at equal central density.
    m,r = row["mass"],row["km"]
    c = m/r
    w = poly(c,.552,3.304,-35.211,180.61,-326.48)
    kepler = eos.C*sqrt(m*eos.SUN/(r*1000)**3)*w/(2*pi)
    u = spin/kepler if kepler>0 else 10.
    if u>=1:
        return None
    d = expm1(.203*u*u)+.1611*log1p(-(u/1.1)**4)**2
    dr = d*poly(c,1,-15.496,442.60,-4945.62,23458.06,-40544.25)
    dm = expm1(1.127*u*u)*poly(c,-.016,3.123,-20.721,41.202,-6.464)
    return dict(mass=m*(1+dm),km=r*(1+dr),kepler=kepler,ratio=u,
                in_window=.09<=c<=.21 and u<.8 and dm>=0 and dr>=0)


def distance(r,interval):
    return r-min(max(r,interval[0]),interval[1])


def radial(gas,row,n):
    # Independent areal reconstruction for each spherical background underlying
    # a central radio-mass comparison. No rotation enters this stability test.
    H = row["h"]
    R = row["km"]*1000
    scale = 4*pi*eos.G*RHO*(R/eos.C)**2
    def ep(t):
        e,p,c = gas.at(t)
        return scale*e,scale*p,c
    e0,p0,_ = ep(H)
    a = 1.e-7
    def rhs(r,y):
        m,h = y
        e,p,_ = ep(h)
        return r*r*e,-(m/r**2+r*p)/(1-2*m/r)
    sol = solve_ivp(rhs,(a,1.),(e0*a**3/3,H-.5*(e0/3+p0)*a*a),
                    rtol=5.e-11,atol=2.e-14,method="DOP853",max_step=.021,dense_output=True)
    if not sol.success:
        raise ArithmeticError("unresolved radial check")
    def fields(r):
        m,h = sol.sol(r)
        e,p,cs = np.array([ep(x) for x in h]).T
        q = 1-2*m/r
        f = row["lapse"]*np.exp(-h)
        g = (m/r**2+r*p)/q
        return m,None,e,p,cs,q,f,g
    grid = s.operators(dict(R=R,fields=fields),n,"uniform")
    vals = s.spectrum(grid,"boost")
    return dict(square=vals["square"][0],ref=vals["reference"][0],speed=vals["sound2"],
                residual=max(abs(sol.y[0,-1]*R/(row["mass"]*eos.SUN)-1),abs(sol.y[1,-1]/H)))


def scan(gas,axis):
    # Independent samplings, retain all rises and falls. No extrapolation above
    # the first mass maximum for the radius screen.
    @lru_cache(None)
    def get(h):
        return star(gas,float(h),axis)
    n = 72 if axis=="count" else 103
    hs = list(np.geomspace(.008,1.35,n))
    if .008<gas.threshold<1.35:
        hs.append(gas.threshold)
    hs.sort()
    curves = [get(h) for h in hs]
    turning = [i for i in range(1,len(hs)-1) if curves[i-1]["mass"]<curves[i]["mass"]>=curves[i+1]["mass"]]
    peaks = []
    for i in turning:
        z = minimize_scalar(lambda h:-get(h)["mass"],method="bounded",
                            bounds=(hs[i-1],hs[i+1]),options={"xatol":2.e-7})
        peaks.append(get(z.x))
    top = peaks[0] if peaks else curves[-1]
    ascending = [r for r in curves if r["h"]<top["h"]]+[top]
    def match(target,spin):
        # The edge of the spin approximation is never bridged by a root.
        def mass(h):
            row = get(h)
            return rotate(row,spin) if spin else row
        last = None
        for row in ascending:
            current = mass(row["h"])
            if current is None:
                last = None
                continue
            if last is not None and last[1]<=target<=current["mass"]:
                root = brentq(lambda h:mass(h)["mass"]-target,last[0],row["h"],xtol=2e-9)
                basis = get(root)
                predicted = mass(root)
                return dict(base=basis,km=predicted["km"],mass=predicted["mass"],
                            valid=predicted.get("in_window",True),spin_ratio=predicted.get("ratio",0.))
            last = row["h"],current["mass"]
        return None
    rows = {}
    for case,rec in INPUT["radio"].items():
        offsets = (0,) if case=="triple" else (-1,0,1)
        for offset in offsets:
            for readout in (("static",) if case=="triple" else ("static","spin")):
                spin = rec["spin_hz"] if readout=="spin" else 0
                row = match(rec["mass"]+offset*rec["width"],spin)
                if row is not None:
                    if case!="triple":
                        row["errors"] = [distance(row["km"],v["range"]) for v in INPUT["radius_km"][case]]
                    if offset==0 and (spin or case=="triple"):
                        row["radial"] = radial(gas,row["base"],400 if axis=="count" else 720)
                rows[f"{case}/{offset}/{readout}"] = row
    return dict(curve=curves,peaks=peaks,upper=top,rows=rows,max_defect=max(r["vacuum"] for r in get_all(curves,peaks,rows)))


def get_all(curves,peaks,rows):
    return curves+peaks+[r["base"] for r in rows.values() if r]


def archive():
    return dict(**s.hashes(),measurements=sha(DATA),solver=sha(Path(__file__)))


def run(axis,strength,gate=None,speed=None):
    k = float(strength)
    params = dict(axis=axis,strength=strength)
    if gate is not None:
        params.update(gate=gate,speed=speed)
        gas = Material(k,float(gate),SLOPES[speed])
    else:
        gas = Material(k)
    return dict(inputs=archive(),parameters=params,**scan(gas,axis))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
