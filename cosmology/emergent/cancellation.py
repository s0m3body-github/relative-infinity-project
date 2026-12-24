"""Neumann scalar Green function, constrained waves and implicit response."""
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[var]="1"
import json
import sys
import unittest
from types import SimpleNamespace
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import carrier as c,radar as r

NAME = "recurring-cosmos-cancellation-run"
RECIPE = r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {k:sha(r.HERE/k) for k in ("carrier.py","cancellation_forecast.json","cancellation.py",
           "cancellation.md","test_cancellation.py")}
SOURCES.update(motion=sha(r.Path(c.motion.__file__)),recipe=sha(RECIPE))
FORECAST = json.loads((r.HERE/"cancellation_forecast.json").read_bytes())
BASE = tuple(FORECAST["angle_parameters_Q_over_4"])
AT = FORECAST["predicted_lambda"]
TYPES = (.40,.45,.50,.55,.60,.65,.70,.75,.80,.85)
KNOTS = (.001,.002,AT,.004,.008,.016,.05,.125,.25,.5,1.)


class Grid:
    def __init__(self,length,order):
        self.length = length
        self.mu = c.OMEGA/c.SPEED
        self.n = n = order+1
        self.H = H = length/2
        t = -np.cos(np.arange(n)*np.pi/order)
        scale = np.log1p(H/4)/2
        self.x = x = 4*np.expm1(scale*(t+1))
        T = np.polynomial.chebyshev.chebvander(t,order+1)
        j = np.arange(2,n)
        antideriv = np.column_stack((t,.5*t*t,T[:,j+1]/(2*(j+1))-T[:,j-1]/(2*(j-1))))
        inv = T[:,:n].T.copy()*(2/order)
        inv[[0,-1]] *= .5
        inv[:,[0,-1]] *= .5
        self.I = I = ((antideriv-antideriv[0])@inv)*((4+x)*scale)
        self.W = I[-1]
        l,rgt = np.cosh(self.mu*x),np.cosh(self.mu*(H-x))
        self.green = -self.mu/np.sinh(self.mu*H)*(rgt[:,None]*I*l+l[:,None]*(self.W-I)*rgt)
        self.eye = np.eye(n)

    def seed(self,a):
        rows = []
        for angle in a:
            z = c.profile(self.x,angle,1.,1.)[0]
            rows.extend([z.real,z.imag])
        return np.r_[np.concatenate(rows),np.cos(a)]

    def split(self,y):
        m = len(y)//(2*self.n+1)
        z = y[:-m].reshape(m,2,self.n)
        return z[:,0],z[:,1],y[-m:]

    def residual(self,y,a,load,gains,offset):
        n,I = self.n,self.I
        A,B,w = self.split(y)
        m = len(a)
        D = A*A+B*B
        h = load*(self.green@(2*gains@(A*A-B*B)))
        mass = 1+gains[:,None]*(offset+h)
        res,db = np.zeros_like(y),np.zeros_like(y)
        J = np.zeros((len(y),len(y)))
        dh = np.zeros((n,len(y)))
        for i in range(m):
            u,v = slice(2*i*n,(2*i+1)*n),slice((2*i+1)*n,(2*i+2)*n)
            dh[:,u] = 4*load*gains[i]*self.green*A[i]
            dh[:,v] = -4*load*gains[i]*self.green*B[i]
        for i in range(m):
            u,v = slice(2*i*n,(2*i+1)*n),slice((2*i+1)*n,(2*i+2)*n)
            ix = 2*i*n
            iw = len(y)-m+i
            x,z = A[i],B[i]
            p,q = mass[i]+D[i]+w[i],mass[i]-D[i]-w[i]
            res[u] = x-x[0]+I@(p*z)
            res[v] = z+I@(q*x)
            res[ix],res[iw] = self.W@D[i]-a[i],z[-1]
            V = (I*z)*gains[i]
            U = (I*x)*gains[i]
            db[u],db[v] = V.sum(axis=1),U.sum(axis=1)
            J[u] = V@dh
            J[v] = U@dh
            J[u,u] += self.eye+I*(2*x*z)
            J[u,ix] -= 1.
            J[u,v] += I*(p+2*z*z)
            J[v,u] += I*(q-2*x*x)
            J[v,v] += self.eye-I*(2*x*z)
            J[u,iw],J[v,iw] = I@z,-I@x
            J[ix,u],J[ix,v] = 2*self.W*x,2*self.W*z
            J[iw,ix+2*n-1] = 1.
        return res,J,db,h

    def solve(self,angles,load,gains=None,offset=0.,seed=None):
        a = np.asarray(angles)
        weights = np.ones_like(a) if gains is None else np.asarray(gains)
        y = self.seed(a) if seed is None else seed.copy()
        for iteration in range(13):
            f,J,db,h = self.residual(y,a,load,weights,offset)
            error = float(np.max(abs(f)))
            lu = lu_factor(J)
            if error<2.e-13 and iteration>=1:
                break
            y -= lu_solve(lu,f)
        else:
            raise ArithmeticError("stationary Newton residual")
        A,B,w = self.split(y)
        if min(w)<=0 or min(A[:,0])<=0 or np.min(1+h+offset)<=0:
            raise ArithmeticError("lost rest branch")
        fraction = lu_solve(lu,-db)[-len(a):]/w
        S = 2*weights@(A*A-B*B)
        energy = float(4*(w@a)+2*self.W@(((A*A+B*B)**2).sum(axis=0)-.5*h*S))
        scalar = float(2*self.W@S)
        return SimpleNamespace(y=y,A=A,B=B,h=h,w=w,energy=energy,scalar=scalar,error=error,
            D=(1+offset)*scalar-energy,potential=float(h[0]),response=fraction,
            contrast=float(fraction[-1]-fraction[0]),weight=scalar/energy,
            edge=float(np.max(abs(A[:,-1]))))

    def expansion(self,angles):
        # Taylor coefficients, not raw derivatives. Six monomials through load^2 b.
        a = np.asarray(angles)
        p = self.solve(a,0.)
        lu = lu_factor(self.residual(p.y,a,0.,np.ones_like(a),0.)[1])
        Y = np.zeros((3,2,len(p.y)))
        Y[0,0] = p.y
        def product(x,z):
            out = np.zeros_like(x)
            for i in range(3):
                for j in range(2):
                    for k in range(i+1):
                        for t in range(j+1):
                            out[i,j] += x[k,t]*z[i-k,j-t]
            return out
        for i,j in ((0,1),(1,0),(1,1),(2,0),(2,1)):
            Z = Y[:,:,:-len(a)].reshape(3,2,len(a),2,self.n)
            A,B = Z[:,:,:,0],Z[:,:,:,1]
            W = Y[:,:,-len(a):,None]
            aa,bb = product(A,A),product(B,B)
            D = aa+bb
            mass = np.zeros_like(A)
            mass[0,0] = 1.
            mass[0,1] = 1.
            mass[1:] = (2*(aa-bb).sum(axis=2,keepdims=True)[:2])@self.green.T
            f = np.zeros_like(p.y)
            F = f[:-len(a)].reshape(len(a),2,self.n)
            F[:,0] = product(B,mass+D+W)[i,j]@self.I.T
            F[:,1] = product(A,mass-D-W)[i,j]@self.I.T
            F[:,0,0] = D[i,j]@self.W
            Y[i,j] = lu_solve(lu,-f)
        w = Y[:,:,-len(a):]
        tau = w[:,1].copy()
        for i in range(3):
            for k in range(1,i+1):
                tau[i] -= w[k,0]*tau[i-k]
            tau[i] /= w[0,0]
        return (tau[1:,-1]-tau[1:,0]).tolist()


def gravity(grid,a,load):
    x,y = (grid.solve((v,),load) for v in a)
    return x.weight-y.weight


def trial(key):
    i,j,L,n = map(int,key.split("_"))
    pair = TYPES[i],TYPES[j]
    g = Grid(L,n)
    memo = {}
    def C(x):
        if x not in memo:
            memo[x] = g.solve(pair,x)
        return memo[x].contrast
    co = g.expansion(pair)
    vals = [C(x) for x in KNOTS]
    roots = []
    for lo,hi in zip(KNOTS,KNOTS[1:]):
        if C(lo)*C(hi)<0:
            root = float(brentq(C,lo,hi,xtol=2.e-11))
            roots.append(dict(load=root,bracket=[lo,hi],clock=C(root),energy=gravity(g,pair,root)))
    energy = gravity(g,pair,AT)
    return dict(angles=pair,knots=KNOTS,clock=vals,at=C(AT),energy=energy,coeff=co,
                leading_root=-co[0]/co[1] if co[1] else None,roots=roots,
                residual=max(v.error for v in memo.values()),edge=max(v.edge for v in memo.values()))


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags = [k for k,x in data.items() if "lost" in x]
    matrix,primary = {},{}
    for key,v in data.items():
        i,j,L,n = key.split("_")
        if n!="160":
            continue
        a = data[f"{i}_{j}_{L}_112"]
        if "lost" in a or "lost" in v:
            continue
        change = abs(v["at"]-a["at"])
        sign = int(np.sign(v["at"])) if abs(v["at"])>4*max(change,1.e-13) else 0
        def loads(x):
            return [z["load"] for z in x["roots"]]
        ra,rb = loads(a),loads(v)
        if len(ra)!=len(rb):
            flags.append(key+" root count")
        row = dict(pair=v["angles"],C=v["at"],G=v["energy"],change=change,sign=sign,
                   roots=rb,coarse=ra,coeff=v["coeff"],leading_root=v["leading_root"])
        matrix.setdefault(L,[]).append(row)
        if tuple(v["angles"])==BASE:
            top = data[f"{i}_{j}_{L}_208"]
            if "lost" in top:
                continue
            primary[L] = dict(fine=top,mid=v,coarse=a,delta_C=top["at"]-v["at"],
                delta_G=top["energy"]-v["energy"],error_G=top["energy"]-FORECAST["predicted_G"],
                root_offsets=[x-AT for x in loads(top)])
    audit = {}
    for L,rows in matrix.items():
        all_roots = [v for q in rows for v in q["roots"]]
        audit[L] = dict(pairs=len(rows),with_root=sum(bool(x["roots"]) for x in rows),
            signs=[sum(x["sign"]==k for x in rows) for k in (-1,0,1)],
            span=[min(all_roots),max(all_roots)] if all_roots else [],
            worst=max(rows,key=lambda x:abs(x["C"])),largest_change=max(x["change"] for x in rows))
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_cancellation"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,
                primary=primary,matrix=matrix,audit=audit,forecast=FORECAST,
                polynomial_root=-FORECAST["C_linear"]/FORECAST["C_quadratic"])


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except ArithmeticError as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
