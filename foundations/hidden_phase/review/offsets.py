"""Numerical exploration of the two log-speed intervals. NumPy and SciPy."""
import json
from pathlib import Path
from math import sin,cos,cosh,sinh,atan,acosh,tan,log,exp,atan2
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from strip import progress, require

HERE = Path(__file__).parent


class Profile:
    def __init__(self,a,h,threshold):
        self.k = sin(a)*cosh(h)
        self.a = a
        self.eta = threshold
        self.A = sin(a)*sinh(24*self.k)
        self.B = cos(a)*cosh(24*self.k)
        self.rmax = self.inverse(threshold)
        self.p0 = self.inverse(self.read(0)-threshold)
        # Work with exact inverse aperture at each numerical trial.
        self.grid = np.linspace(0,self.rmax-1e-6,1025)
        values = 5/3*np.arctan(self.A/(self.B+np.cosh(2*self.k*self.grid)))
        self.targets = np.arccosh(self.A/np.tan(.6*(values-threshold))-self.B)/(2*self.k)

    def read(self,x):
        return 5/3*atan2(self.A,self.B+cosh(2*self.k*x))

    def direct(self,x):
        def f(y):
            return np.arctan(tan(self.a/2)*np.tanh(self.k*y))
        return 5/3*(f(x+12)-f(x-12))

    def inverse(self,w):
        return acosh(max(1.,self.A/tan(.6*w)-self.B))/(2*self.k)

    def target(self,r):
        return self.inverse(self.read(r)-self.eta)

    def least(self,u,v):
        # log((p+u)/(r+v)) on r+v>0. Include an allowed endpoint at zero.
        valid = self.grid+v>0
        ratio = (self.targets+u)/np.where(valid,self.grid+v,1.)
        i = int(np.argmin(np.where(valid,ratio,np.inf)))
        a,b = max(self.grid[max(i-2,0)],-v+1e-12),self.grid[min(i+2,len(self.grid)-1)]
        def objective(r):
            return log((self.target(r)+u)/(r+v))
        fit = minimize_scalar(objective,bounds=(a,b),method="bounded",options={"xatol":2e-10})
        require(fit.success,"distance minimization")
        return min((float(fit.fun),float(fit.x)),(objective(a),float(a)))

    def measure(self,z):
        U = self.least(-z,-z)[0]
        V = self.least(z,z)[0]
        require(U>=V-1e-12 and V>0,"order")
        U = max(U,V)
        lo=hi=0.
        cross = 0.
        if z<self.p0:
            neg_lo,r1 = self.least(-z,z)
            hi,r2 = self.least(z,-z)
            lo = -neg_lo
            cross = hi-lo
        width = max(0.,cross/2)
        P,n,m,tail = progress(U,V,width)
        return dict(z=z,U=U,V=V,low=lo,high=hi,half=width,n=n,m=m,rate=1/P,rate_lower=1/(P+tail),tail=tail,
                    separate=1/U+1/V,advantage=P/max(U*V/(U+V),min(V,width))-1)

    def scan(self,z):
        d = self.measure(z)
        # Challenge both extrema with the direct arctangent profile.
        err = 0.
        x = np.linspace(0.,42.,4097)
        if z < self.p0 and d["low"]<=d["high"]:
            for lr in (d["low"],d["high"]):
                peak = float(np.max(np.abs(self.direct(z+x)-self.direct(z-exp(lr)*x))))
                err = max(err,abs(peak-self.eta))
        return dict(d,edge_error=err)


def explore(row,old):
    j = row["j"]
    require(j==old["j"],"common phase")
    tests = []
    for threshold in (.01,.02,.04):
        m = Profile(row["a"],row["h"],threshold)
        def boundary(which):
            def gap(z):
                d = m.measure(z)
                if which=="cross":
                    return d["high"]-d["low"]
                if which=="joint":
                    return 4*d["half"]-d["U"]-d["V"]
                if which=="inner":
                    return d["half"]-d["V"]
                return 2*d["half"]-d["V"]
            # Sign-change witnesses. No uniqueness claim from a numerical root.
            lo,hi = .0001,min(m.p0-.0001,6.99)
            require(gap(lo)>0>gap(hi),("bracket",j,threshold,which,gap(lo),gap(hi)))
            return brentq(gap,lo,hi,xtol=1e-10)
        zs = {name:boundary(name) for name in ("inner","joint","two","cross")}
        require(0<zs["inner"]<zs["joint"]<zs["two"]<zs["cross"],"order of crossings")
        visits = [0.,.01,.1,.25,.5,.75,1.,1.5,2.,3.,row["shift"],6.9]
        visits += [zs["joint"]+(zs["two"]-zs["joint"])*j/8 for j in range(1,8)]
        records = [m.scan(z) for z in visits]
        err = 0.
        if threshold==.02:
            err = max(abs(records[0]["rate"]-old["aligned"]),
                      abs(records[10]["rate"]-old["origin"]))
        winner = max(records,key=lambda d:d["advantage"])
        tests.append(dict(threshold=threshold, roots=zs, best=winner, agreement=err,
            tail=max(d["tail"] for d in records),edge_error=max(d["edge_error"] for d in records), baseline=records[0]["rate"],
            from_zero=records[10]["rate"], probes=records if j==14 else []))
    return dict(j=j,tests=tests)


def inputs():
    data = HERE/"data"
    rows = json.loads((data/"outgoing.json").read_text())["rows"]
    old = json.loads((data/"dilation-probes.json").read_text())["rows"]
    return list(zip([r for r in rows if 13<r["j"]<15],old,strict=True))


if __name__=="__main__":
    print(json.dumps([explore(r,t) for r,t in inputs()],indent=2))
