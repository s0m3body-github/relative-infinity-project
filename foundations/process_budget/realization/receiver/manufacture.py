"""Convert already issued position witnesses to static two-level mixing layers."""
from dataclasses import dataclass
from functools import lru_cache
import json
from math import comb, sqrt, pi
import numpy as np
from .. import certificate as c, five


@dataclass(frozen=True)
class Chip:
    n: int
    layers: tuple
    phases: np.ndarray
    route: np.ndarray
    stations: tuple
    arrival: int
    audit: dict


def columns(n,labels):
    return np.array([[sqrt(comb(n,k)*(2/3)**(n-k)*(1/3)**k)*np.exp(1j*k*t*pi/128)
                      for t in labels] for k in range(n+1)])


def design(size,r):
    """The maps into orthogonal modes at zero are specified even outside the fit."""
    if size not in (3,5) or r not in (1,2):
        raise ValueError("Unregistered design")
    labels = [104,112,120] if size==3 else [104,108,112,116,120]
    if size==3:
        n = {1:16,2:33}[r]
        data = json.loads((c.HERE/"transfer.json").read_text())["results"][f"band-{r}"]
        mats = c.matrices(n,data["raw"],data["unit"])
        a,b,extra = [np.array(x,complex) for x in mats]
        side = {18:extra/100,42:a/r,54:24*b/(25*r),66:b/(25*r)}
        rest = (1-r/100)*extra
    else:
        data = five.archive()[f"both-{r}"]
        n = data["n"]
        blocks = [np.array(five.unpack(w),complex) for w in data["raw"]]
        side = {18+12*j:b/r for j,b in enumerate(blocks)}
        rest = np.array(five.gram(n),complex)-sum(blocks)
    pos = {0:rest,**side}
    if r==2:
        pos.update({-x:b for x,b in side.items()})
    x = columns(n,labels)
    q,tri = np.linalg.qr(x,mode="complete")
    y = np.vstack([np.linalg.cholesky(a).conj().T for a in pos.values()])
    # Map the five (or three) independent columns and complete isometrically at zero.
    image = np.linalg.solve(tri[:size].T,y.T).T
    embed = np.vstack([image@q[:,:size].conj().T,q[:,size:].conj().T])
    places = np.r_[np.repeat(list(pos),size),np.zeros(n+1-size,int)]
    return n,x,embed,places,tuple(pos)


def mesh(embed):
    d,b = embed.shape
    work = embed.copy()
    steps = [[] for _ in range(d+b-2)]
    for j in range(b):
        for i in range(d-1,j,-1):
            a,v = work[i-1:i+1,j]
            norm = np.hypot(abs(a),abs(v))
            if norm==0:
                continue
            c0,s0 = a/norm,v/norm
            left,right = work[i-1:i+1].copy()
            work[i-1] = c0.conjugate()*left+s0.conjugate()*right
            work[i] = -s0*left+c0*right
            steps[2*j+d-1-i].append((i-1,c0,s0))
    phases = np.ones(d,complex)
    phases[:b] = np.exp(1j*np.angle(np.diag(work)))
    layers = []
    for layer in reversed(steps):
        if not layer:
            continue
        i,c0,s0 = map(np.array,zip(*layer))
        if len(set(i)|set(i+1))!=2*len(i):
            raise ArithmeticError("Overlapping gates")
        layers.append((i,c0,s0))
    return phases,tuple(layers)


def dense(d,phases,layers):
    """Diagnostic transfer matrix, never used to step the receiver."""
    w = np.diag(phases)
    for i,c0,s0 in layers:
        a,b = w[i],w[i+1]
        w[i] = c0[:,None]*a-s0.conj()[:,None]*b
        w[i+1] = s0[:,None]*a+c0.conj()[:,None]*b
    return w


@lru_cache(None)
def make(size,r):
    n,x,w,places,stations = design(size,r)
    d = len(places)
    phases,gates = mesh(w)
    path = np.sign(places)*np.minimum(np.arange(67)[:,None],np.abs(places))
    mix = dense(d,phases,gates)
    design_error = np.linalg.norm(w.conj().T@w-np.eye(n+1),2)
    audit = dict(design=float(design_error),mesh=float(np.linalg.norm(mix[:,:n+1]-w,2)),
                 unitary=float(np.linalg.norm(mix.conj().T@mix-np.eye(d),2)),
                 condition=float(np.linalg.cond(x)),colors=d,layers=len(gates),
                 rotations=sum(len(j) for j,_,_ in gates))
    # Three lengths of 12, outer splitter, occupation, phases, mesh, routing, tag.
    arrival = 36+1+n+1+len(gates)+66+1
    if arrival>=360 or audit["mesh"]>=1e-8 or audit["unitary"]>=1e-10:
        raise ArithmeticError("Invalid pointer path")
    return Chip(n,gates,phases,path,stations,arrival,audit)


def rounded(chip,bits):
    """Angles rounded at spacing 2**-bits radians. Bound the operator error layer by layer."""
    from dataclasses import replace
    def snap(a):
        return np.rint(a*(2**bits))/(2**bits)
    p = np.exp(1j*snap(np.angle(chip.phases)))
    total = max(abs(p-chip.phases))
    out = []
    for i,a,b in chip.layers:
        u = snap(np.arctan2(abs(b),abs(a)))
        c0 = np.cos(u)*np.exp(1j*snap(np.angle(a)))
        s0 = np.sin(u)*np.exp(1j*snap(np.angle(b)))
        total += np.max(np.hypot(abs(c0-a),abs(s0-b)))
        out.append((i,c0,s0))
    return replace(chip,phases=p,layers=tuple(out)),float(total)
