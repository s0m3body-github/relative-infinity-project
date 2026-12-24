"""Search longer gradient filters with fixed work and angular conditions."""
from itertools import product, permutations, combinations_with_replacement
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.optimize import minimize
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import survey as a

HERE = a.HERE
RECIPE = HERE.parents[5]/"rip_queue/recipes/world-isotropy-extended-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("extended.py","extended.md","test_extended.py","cover_results.json")
SOURCES = {**a.SOURCES,**{k:sha(HERE/k) for k in FILES},"extension":sha(RECIPE)}


class Design:
    def __init__(self,degree,full):
        self.full = full
        self.extra = [(i,j,k) for r in range(3,degree+1)
                      for i,j,k in product(range(r+1),repeat=3) if j>=k and i+j+k==r]
        self.dim = 2+int(not full)+len(self.extra)
        reach = 2*degree+1
        self.keys = [v for v in product(range(reach+1),repeat=3) if 0<sum(v)<=reach
                     and v[0]>=v[1]>=v[2]]
        self.mult = np.array([len(set(permutations(k)))*2**np.count_nonzero(k) for k in self.keys])
        axes = np.array(self.keys).T
        self.s = (axes*axes).sum(axis=0)
        q = (axes**4).sum(axis=0)-3*((axes*np.roll(axes,1,axis=0))**2).sum(axis=0)
        m = 2*reach+2
        p = 4*np.sin(np.pi*np.arange(m)/m)**2
        cart = np.stack(np.meshgrid(p,p,p,indexing="ij"),axis=-1)
        G = self.grid(cart)[1].reshape((m,m,m,self.dim+1,self.dim+1))
        self.A = -np.fft.ifftn(G,axes=(0,1,2)).real[tuple(axes)]
        self.J = np.einsum("i,ijk->jk",q*self.mult/(18*self.s),self.A)
        self.F,self.G = self.mesh(5)
        self.fine = self.mesh(15)

    def basis(self,p):
        x,y,z = p.T
        P = x+y+z
        Q = x*x+y*y+z*z
        cols = [1+x/24+3*x*x/640,-.1*(P+Q/12+x*P/24),.01*P*P]
        if not self.full:
            cols.append(.02*(-5*Q/22-5*x*P/11+x*x/2))
        u,v,w = p.T/4
        for i,j,k in self.extra:
            h = v**j*w**k
            if j!=k:
                h += v**k*w**j
            cols.append(.1*u**i*h)
        return np.stack(cols,axis=1)

    def grid(self,p):
        p = p.reshape(-1,3)
        f = np.stack([self.basis(np.roll(p,-i,axis=-1)) for i in range(3)],axis=1)
        return f.reshape(-1,self.dim+1),np.einsum("ij,ijk,ijl->ikl",p,f,f)

    def mesh(self,n):
        return self.grid(np.array(list(combinations_with_replacement(np.linspace(0,4,n),3))))

    def bonds(self,v):
        x = np.r_[1.,v]
        return self.A@x@x

    def angular(self,v):
        x = np.r_[1.,v]
        return x@self.J@x

    def inequalities(self,power):
        R = (self.s.astype(float)**power)[:,None,None]*self.A
        def values(z):
            v = np.r_[1.,z[:-1]]
            return np.r_[R@v@v-z[-1],self.F@v-.01,3.98-(4*z[0]/3)*(self.G@v@v)]
        def jac(z):
            v = np.r_[1.,z[:-1]]
            q = self.G@v
            grad = -8*z[0]/3*q[:,1:]
            grad[:,0] -= 4/3*(q@v)
            mat = np.vstack((2*(R@v)[:,1:],self.F[:,1:],grad))
            return np.column_stack((mat,np.r_[-np.ones(len(R)),np.zeros(len(mat)-len(R))]))
        return values,jac

    def initial(self,seed):
        rng = np.random.default_rng(seed)
        v = np.zeros(self.dim)
        if self.full or seed%2:
            v[:2] = 1.27,1.04
        else:
            v[:3] = 1.07,.286,-1.4
        if seed:
            v[:2] += rng.uniform(-.28,.28,2)
            if not self.full:
                v[2] += rng.uniform(-.9,.9)
            v[-len(self.extra):] = rng.normal(0,[.001,.01,.08][seed%3],len(self.extra))
        return v

    def trial(self,seed,power):
        fun,jac = self.inequalities(power)
        v = self.initial(seed)
        x0 = np.r_[v,min(0.,min(self.bonds(v)*self.s**power))]
        def eq(z):
            return self.angular(z[:-1])
        def eq_jac(z):
            return np.r_[2*(self.J@np.r_[1.,z[:-1]])[1:],0.]
        result = minimize(lambda z:-z[-1],x0,jac=lambda z:np.r_[np.zeros(self.dim),-1.],
                 method="SLSQP",bounds=[(.25,2.5),(-3.,4.)]+[(-5.,5.)]*(self.dim-2)+[(None,.1)],
                 constraints=[dict(type="eq",fun=eq,jac=eq_jac),dict(type="ineq",fun=fun,jac=jac)],
                 options=dict(maxiter=350,ftol=1.e-12))
        v = result.x[:-1]
        x = np.r_[1.,v]
        bonds = self.bonds(v)
        F,G = self.fine
        lam = float((G@x@x).max())
        filt = float((F@x).min())
        angular = float(self.angular(v))
        strength = lam*4*v[0]/3
        return dict(v=v.tolist(),angular=angular,minimum=float(bonds.min()),
                    margin=float(min(bonds*self.s**power)),where=self.keys[np.argmin(bonds)],
                    negative=int((bonds<0).sum()),filt=filt,geometry=strength,previous=lam*a.c.SIGMA**2,
                    iterations=int(result.nit),status=int(result.status),
                    candidate=bool(abs(angular)<1.e-9 and bonds.min()>1.e-12 and
                                   strength<4. and filt>0.))


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_extended")
        z = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    r,mode,weight,seed = key.split("-")
    design = Design(int(r),mode=="full")
    return design.trial(int(seed),int(weight))


def score():
    data,ids = collect("world-isotropy-extended-run",GRID,lambda z:z["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    rows = {k:data[k,]["row"] for k in GRID["part"][1:]}
    groups = {}
    for key in sorted({k.rsplit("-",1)[0] for k in rows}):
        group = [k for k in rows if k.rsplit("-",1)[0]==key]
        good = [k for k in group if rows[k]["candidate"]]
        best = max(good or group,key=lambda k:rows[k]["margin"])
        groups[key] = dict(count=len(group),passes=len(good),best=best)
    return dict(sources=SOURCES,inputs=ids,flags=flags,tests=tests,groups=groups,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True)
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
