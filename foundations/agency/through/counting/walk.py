"""Independent finite travelling meters, with site noise and a final sum."""
from math import cos,sin,pi,prod,fsum
from functools import lru_cache
import numpy as np
from .rate import layout,envelope
from ..imprint.serial import coherent

MODES = ("ideal","reverse","phase","forget","tilt","stagger")


def program(n,mode):
    if mode not in MODES:
        raise ValueError(mode)
    angles = [((j+2)//2)*pi/(2*(n+1)) for j in range(n)]
    if mode=="reverse":
        angles.reverse()
    if mode in ("tilt","stagger"):
        for i in range(n):
            angles[i] += pi/1800*(-1 if mode=="stagger" and i%2 else 1)
    return angles,{"phase":.99,"forget":0.}.get(mode,1.)


def update(x,a,c,d):
    # A real symmetric density matrix is stored as its 00, 01 and 11 entries.
    u,v,w = x
    return (a*a*u+2*a*c*v+c*c*w, a*c*u+(a*d+c*c)*v+c*d*w, c*c*u+2*c*d*v+d*d*w)


def damp(x,retain):
    return x[0],retain*x[1],x[2]


@lru_cache(None)
def block(n,mode):
    a,retain = program(n,mode)
    joint = end = local = (1.,0.,0.)
    singles = []
    for angle in a:
        c,s = cos(2*angle),sin(2*angle)
        p = ((1+c)/2,s/2,(1-c)/2)
        joint = damp(update(joint,*p),retain)
        end = damp(update(end,c,s,-c),retain)
        singles.append(p[0]*local[0]+2*p[1]*local[1]+p[2]*local[2])
        other = update(local,c,s,-c)
        local = damp(tuple((x+y)/2 for x,y in zip(local,other)),retain)
    return dict(extreme=end[0],joint=joint[0]+joint[2],local=fsum(singles)/n)


def device(n,b,mode):
    groups = [(k,size,block(size,mode)) for size,k in layout(n,b)]
    # Only an all-X block can undercount by more than its allowance.
    # All I is exactly fixed. All X simultaneously realizes every undercount risk.
    return dict(joint=prod(t["joint"]**k for k,_,t in groups),
                worst=1-prod((1-t["extreme"])**k for k,_,t in groups),
                local=fsum(k*size*t["local"] for k,size,t in groups)/n)


@lru_cache(None)
def matrix(size,mode):
    """Expand all words and all dephasing paths with their physical amplitudes."""
    angles,retain = program(size,mode)
    bell = 0.
    paths = []
    scores = np.zeros((1<<size,2))
    for mask in range(1 if retain==1. else 1<<size):
        w = mask.bit_count()
        weight = ((1-retain)/2)**w*((1+retain)/2)**(size-w)
        states = np.array([[1.,0.]])
        for j,t in enumerate(angles):
            u = np.array([cos(t),sin(t)])
            states = np.vstack([states,states@(2*np.outer(u,u)-np.eye(2))])
            if mask>>j&1:
                states[:,1] *= -1
        scores += weight*states**2
        paths.append(weight**.5*states)
        if size<=7 and retain==1.:
            bell = coherent(angles)
    a = np.column_stack(paths)
    gram = a@a.T
    gap = abs(gram.mean()-bell) if size<=7 and retain==1. else 0.
    return scores,gram,float(gap)


def full(n,b,mode):
    bins = gram = np.ones((1,1))
    gap = 0.
    for size,k in layout(n,b):
        score,g,check = matrix(size,mode)
        gap = max(gap,check)
        for _ in range(k):
            # Add the report bit to a register that already contains b.
            bins = (np.pad(np.kron(score[:,0:1],bins),((0,0),(0,1)))+
                    np.pad(np.kron(score[:,1:2],bins),((0,0),(1,0))))
            gram = np.kron(g,gram)
    ids = np.arange(1<<n)
    weights = np.array([i.bit_count() for i in ids])
    outside = abs(weights[:,None]-np.arange(b,b+bins.shape[1]))>b
    worst = float((bins*outside).sum(axis=1).max())
    local = fsum(float(gram[ids,ids^(1<<i)].mean()) for i in range(n))
    err = max(gap,float(np.max(abs(bins.sum(axis=1)-1))))
    return dict(worst=worst,joint=float(gram.mean()),local=.5+local/(2*n),error=err)


def audit(n,b):
    rows = {}
    gap = 0.
    for mode in MODES:
        row = device(n,b,mode)
        if n<=9:
            direct = full(n,b,mode)
            gap = max(gap,direct["error"],*(abs(direct[k]-row[k]) for k in row))
        rows[mode] = row
    e = envelope(n,b)
    ideal = rows["ideal"]
    gap = max(gap,abs(ideal["worst"]),abs(ideal["joint"]-2**(-e["serial_bits"])),
              ideal["joint"]-2**(-e["necessary_bits"]))
    return dict(n=n,b=b,meters=n-2*b,layout=e["shape"],rows=rows,error=gap,
                words=len(MODES)*(1<<n) if n<=9 else 0,flags=["contact"] if gap>1e-10 else [])
