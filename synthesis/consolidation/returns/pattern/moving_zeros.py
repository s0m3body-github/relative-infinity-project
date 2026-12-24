"""Direct Thirring scattering on a bounded complex rectangle, without late time data."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import outgoing as o

GRID = dict(separation=o.GRID["separation"],phase=o.PHASES,scan=["16","32"])


def archive():
    return dict(code=sha(Path(__file__)),reference=o.archive())


def source(sep,j):
    x = o.g.m.grid(128,28)
    peak = o.start(x,128,sep,j)[0,len(x)//2].real
    def shape(t):
        return np.exp(1-1/(1-(t/4.)**2)) if abs(t)<4 else 0.
    rot = .5*np.exp(1j*np.pi*j/16)
    def wave(t):
        q = peak*(shape(t)+rot*(shape(t-sep)+shape(t+sep)))
        return q,q
    return wave


def transmit(wave,L,a,tol):
    # Same basis as scattering.py. Re(a) is the intrinsic angle, Im(a) is rapidity.
    lam = np.exp(.5j*a)
    inverse = 1./lam
    decay = np.sin(a)
    def rhs(x,y):
        u,v = wave(x)
        p,q = y.reshape(2,-1)
        diag = .25j*(abs(v)**2-abs(u)**2)
        return np.concatenate((diag*p-.5j*(lam*v+inverse*u)*q,
            -.5j*(lam*v.conjugate()+inverse*u.conjugate())*p-(decay+diag)*q))
    y = np.zeros((2,len(a)),complex)
    y[0] = 1.
    r = solve_ivp(rhs,(-L,L),y.reshape(-1),method="DOP853",t_eval=[L],
                  rtol=tol,atol=.02*tol,max_step=.35)
    if not r.success:
        raise ArithmeticError(r.message)
    return r.y[:len(a),-1]


def cell_solve(residual,lower,upper):
    # A midpoint near zero caused a virtually zero relative difference step.
    # Keep every proposal in the cell whose winding was actually measured.
    seed = .5*(np.asarray(lower)+np.asarray(upper))
    seed[abs(seed)<1.e-14] = 0.
    return least_squares(residual,seed,bounds=(lower,upper),jac="3-point",
                         xtol=1.e-13,ftol=1.e-13,gtol=1.e-14,max_nfev=32)


def run(separation,phase,scan):
    sep,j,n = int(separation),int(phase),int(scan)
    wave = source(sep,j)
    limit = sep+4
    tol = 1.e-7 if n==16 else 1.e-9
    # Odd number of vertical intervals puts the real axis inside a cell.
    x = np.linspace(.015,.66,n+1)
    y = np.linspace(-.41,.41,n+2)
    mesh = x[:,None]+1j*y
    f = np.concatenate([transmit(wave,limit,k,tol)
            for k in np.array_split(mesh.ravel(),n//2)]).reshape(mesh.shape)
    up = np.angle(f[:,1:]*np.conj(f[:,:-1]))
    across = np.angle(f[1:,:]*np.conj(f[:-1,:]))
    turns = np.rint((across[:,:-1]+up[1:,:]-across[:,1:]-up[:-1,:])/(2*np.pi)).astype(int)
    answers,issues = [],[]
    def residue(values):
        z = transmit(wave,limit,np.array([values[0]+1j*values[1]]),tol/20)[0]
        return [z.real,z.imag]
    for i,k in zip(*np.nonzero(turns)):
        result = cell_solve(residue,[x[i],y[k]],[x[i+1],y[k+1]])
        a,b = map(float,result.x)
        err = float(np.linalg.norm(result.fun))
        if (turns[i,k]!=1 or err>1.e-7 or not x[i]<=a<=x[i+1] or not y[k]<=b<=y[k+1]):
            issues.append([int(i),int(k),int(turns[i,k]),a,b,err])
            continue
        answers.append(dict(angle=a,rapidity=b,residual=err,velocity=float(np.tanh(b)),
            Q=4*a,mass=float(4*np.sin(a)),frequency=float(np.cos(a)),
            centre_rate=float(np.cos(a)/np.cosh(b))))
    return dict(parameters=dict(separation=separation,phase=phase,scan=scan),inputs=archive(),
        roots=sorted(answers,key=lambda r:r["rapidity"]),issues=issues,
        winding=int(np.sum(turns)),minimum=float(np.min(abs(f))))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
