"""Evaluate the two vacuum constraints from independent ruler and tilt measurements."""
from itertools import product
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

PROFILES = {
    "line": [[1,0,0]],
    "diagonal": [[1,2,-1]],
    "cross": [[1,0,0],[0,1,0]],
    "triple": [[1,0,0],[0,1,0],[0,0,1]],
    "twist": [[1,1,0],[0,1,1],[1,0,1]],
    "oblique": [[2,1,-1],[-1,2,1],[1,1,2],[0,2,1],[1,-1,0]],
}
GRID = dict(profile=list(PROFILES), slope=["18","55","88"], order=["2","4"],
            pitch=["32","64","128","256","512"])
LAWS = dict(same=(1,1), soft=(.75,.75), stiff=(1.25,1.25),
            no_trace=(1,0), positive=(1,-1), traceless=(1,1/3))
COUNT = 4096


def sample(n):
    return np.random.default_rng(20261222).uniform(-np.pi,np.pi,(n,3))


def surface(x,profile,amplitude):
    if profile == "plane":
        v = np.tile([amplitude,0.,0.],(len(x),1))
        hess = np.zeros((len(x),3,3))
    else:
        waves = np.array(PROFILES[profile],float)
        # Exact worst-case sum for orthogonal axes, triangle bound otherwise.
        lengths = np.linalg.norm(waves,axis=1)
        w = amplitude/lengths/(np.sqrt(len(waves)) if profile in ("cross","triple") else len(waves))
        angle = x@waves.T + np.arange(len(waves))*.37
        v = (np.cos(angle)*w)@waves
        hess = np.einsum("nk,ki,kj->nij",-np.sin(angle)*w,waves,waves)
    speed2 = np.sum(v*v,axis=1)
    if np.max(speed2)>=1:
        raise ValueError("non-spacelike surface")
    return (np.eye(3)-v[:,:,None]*v[:,None,:],
            hess/np.sqrt(1-speed2)[:,None,None],np.sqrt(speed2))


def read(x,profile,amplitude,pitch,order):
    h = 2*np.pi/pitch
    offsets = {2:{1:.5,-1:-.5},4:{1:2/3,-1:-2/3,2:-1/12,-2:1/12}}[order]
    second = {2:{1:1,-1:1},4:{1:4/3,-1:4/3,2:-1/12,-2:-1/12}}[order]
    def field(dx):
        return surface(x+dx,profile,amplitude)
    g,k,speed = field(0.)
    I = np.linalg.inv(g)
    dg = np.zeros((len(x),3,3,3))
    dk = np.zeros_like(dg)
    ddg = np.zeros((len(x),3,3,3,3))
    for a,u in enumerate(h*np.eye(3)):
        for i,c in offsets.items():
            neighbor,tilt,_ = field(i*u)
            dg[:,a] += c*(neighbor-g)/h
            dk[:,a] += c*(tilt-k)/h
            ddg[:,a,a] += second[i]*(neighbor-g)/h**2
        for b,v in enumerate(h*np.eye(3)[:a]):
            for (i,c),(j,d) in product(offsets.items(), repeat=2):
                ddg[:,a,b] += c*d*(field(i*u+j*v)[0]-g)/h**2
            ddg[:,b,a] = ddg[:,a,b]
    # Christoffels and fully covariant Riemann contraction from g only.
    def tensor(expr,*a):
        return np.einsum(expr,*a,optimize=True)
    lower = .5*(dg.transpose(0,2,1,3)+dg.transpose(0,3,2,1)-dg)
    upper = tensor("nab,nbij->naij",I,lower)
    shape = tensor("nij,njkl->nikl",I,lower)
    r = tensor("nik,njl,nklij->n",I,I,ddg)-tensor("nij,nkl,nklij->n",I,I,ddg)
    r += tensor("nik,njl,nail,najk->n",I,I,lower,shape)
    r -= tensor("nik,njl,naik,najl->n",I,I,lower,shape)
    cov = dk - tensor("nbja,nbi->njai",upper,k)-tensor("nbji,nab->njai",upper,k)
    divergence = tensor("nja,njai->ni",I,cov)
    gradient = tensor("naj,niaj->ni",I,cov)
    K = I@k
    return (r,tensor("nij,nji->n",K,K),np.trace(K,axis1=1,axis2=2)**2,
            divergence,gradient,speed)


def run(profile,slope,order,pitch,count=COUNT):
    x = sample(count)
    args = (int(pitch),int(order))
    r,k,t,d,b,speed = read(x,profile,int(slope)/100,*args)
    back = read(x,profile,-int(slope)/100,*args)
    reverse = max(float(np.max(abs(a-sign*y))) for a,y,sign in
                  zip((r,k,t,d,b),back,(1,1,1,-1,-1)))
    # Relative L2 error against fixed scales that remain nonzero for rank one.
    E = np.linalg.norm(k)
    P = np.linalg.norm(b)
    errors = {}
    for law,(A,B) in LAWS.items():
        errors[law] = dict(energy=float(np.linalg.norm(r-A*k+B*t)/E),
                           momentum=float(np.linalg.norm(A*d-B*b)/P))
    X = np.column_stack((k,-t))/E
    y = r/E
    fit,_,rank,sv = np.linalg.lstsq(X,y,rcond=1e-10)
    return dict(parameters=dict(profile=profile,slope=slope,order=order,pitch=pitch),
                source=sha(Path(__file__)), count=count, speed=float(max(speed)),
                errors=errors,reverse=reverse,fit=fit.tolist() if rank==2 else None,
                singular=sv.tolist(),curvature=float(np.linalg.norm(r)/E),
                direction=int(np.sign(r[np.argmax(abs(r))])))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
