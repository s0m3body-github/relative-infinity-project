"""Stationary discrete spectrum on one arc, for balanced initial fields only."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import integrals as g

CASES = ["gauss/"+w for w in g.i.WIDTHS]+[w+"/"+j for w in g.GAPS for j in g.PHASES]
GRID = dict(case=CASES,scan=["128","256"])


def archive():
    return dict(integrals=g.archive(),spectrum=sha(Path(__file__)))


def source(case):
    tag,j = case.split("/")
    n = 64
    x = g.m.grid(n,52)
    if tag=="gauss":
        z,k = g.i.prepare(x,n,j)
        w = float(j[5:])
        def wave(t):
            r = z[0,len(x)//2]*np.exp(-.5*(t/w)**2+1j*k*t)
            return r,r.conjugate()
    else:
        sep = int(tag)
        z = g.packets(x,n,sep,int(j))
        def wave(t):
            f = g.envelope(t)+.5*np.exp(1j*np.pi*int(j)/8)*(g.envelope(t-sep)+g.envelope(t+sep))
            r = z[0,len(x)//2]*f
            return r,r
    return wave,g.account(z,n,0.)


def transmission(wave,L,a,tol):
    # Saalmann (2.2) with (u,-v), swapped rows/columns and the second component negated.
    # Remove exp(kappa*x). The right half propagates J L^dagger J, J=diag(1,-1).
    z = np.exp(.5j*a)
    decay = np.sin(a)
    def rhs(x,y):
        f = y.reshape(4,-1)
        out = np.empty_like(f)
        for j,t in ((0,x),(2,-x)):
            u,v = wave(t)
            w = .5*(z*v+z.conj()*u)
            # Conjugate fields only. The spectral parameter is complex.
            b = .5*(z*v.conjugate()+z.conj()*u.conjugate())
            if j:
                w,b = b.conj(),w.conj()
            out[j] = -1j*w*f[j+1]
            out[j+1] = -1j*b*f[j]-decay*f[j+1]
        return out.reshape(-1)
    y = np.zeros((4,len(a)),complex)
    y[::2] = 1.
    r = solve_ivp(rhs,(-L,0.),y.reshape(-1),method="DOP853",t_eval=[0.],
                  rtol=tol,atol=.02*tol,max_step=.45)
    if not r.success:
        raise ArithmeticError(r.message)
    x,y,v,w = r.y[:,-1].reshape(4,-1)
    f = x*v.conj()-y*w.conj()
    if max(abs(f.imag))>1.e-7:
        raise ArithmeticError("complex transmission")
    return f.real


def run(case,scan):
    n = int(scan)
    wave,bill = source(case)
    L,tol = (34.,2.e-8) if n==128 else (44.,2.e-10)
    grid = np.linspace(.0001,np.pi-.0001,n+1)
    y = transmission(wave,L,grid,tol)
    roots = []
    for j in np.flatnonzero(y[:-1]*y[1:]<=0.):
        a = brentq(lambda p:transmission(wave,L,np.array([p]),tol)[0],grid[j],grid[j+1],xtol=1.e-10)
        if roots and abs(a-roots[-1]["a"])<1.e-8:
            continue
        roots.append(dict(a=float(a),frequency=float(np.cos(a)),Q_branch=4*a,E_branch=float(4*np.sin(a))))
    return dict(parameters=dict(case=case,scan=scan),inputs=archive(),initial=bill,roots=roots,
                transmission=y[::n//32].tolist(),limit=L,tolerance=tol)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
