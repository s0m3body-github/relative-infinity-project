"""Read the released spins with independently chosen local pointers."""
from itertools import product
from math import sqrt, ceil, log
import numpy as np
from . import flight

I = np.eye(2)
X = np.array([[0.,1.],[1.,0.]])
Z = np.diag([1.,-1.])
Y = 1j*X@Z
A = (X,Z)
B = ((Z+X)/sqrt(2),(Z-X)/sqrt(2))
EPS = 1e-10
MODES = ("single","echo","copy","fresh","renewal","logged","backward","frozen")


def travel(depth,mode):
    # A contact port on a unit-speed loop. Marks occupy separate tracks.
    # The outlying d=14 stress control puts its last mark at 54, before H.
    assert 0<=depth<=14
    path = [(0,"source")]
    for j in range(1,depth+1):
        site = min(4*j,54)
        path.append((site,"mark"))
        if mode in ("copy","echo"):
            path.append((site+1,mode))
    path.extend([(56,"H" if mode!="frozen" else "idle"),(64,"source")])
    assert all(x[0]<y[0] for x,y in zip(path,path[1:]))
    # Each second encounter closes the interaction on the SAME mark.
    events = {"copy":["hit","copy","hit"],"echo":["hit","hit"]}
    visibility = 1.
    for position,event in path:
        if event=="mark":
            visibility *= flight.mark("pure",15/16,events.get(mode,["hit"]))
    if mode=="logged":
        visibility *= flight.mark("pure",0.,["hit"])
    return path,visibility


def conditional(rho):
    # Z_R measured on every partner. Apply the correction X^r to L.
    # Z on the third corrected L sets the phase correction on the second.
    for r,s,t,z in product(range(2),repeat=4):
        ids = [((a^r)*2+r)*16+((b^s)*2+s)*4+2*(z^t)+t
               for a,b in product(range(2),repeat=2)]
        block = rho[np.ix_(ids,ids)]
        fix = np.kron(I,Z if z else I)
        yield (r,s,t,z),fix@block@fix


def pointer(rho):
    probs = np.zeros((2,2,2,2))
    for x,y,a,b in product(range(2),repeat=4):
        px = (I+(-1)**a*A[x])/2
        py = (I+(-1)**b*B[y])/2
        probs[x,y,a,b] = np.trace(np.kron(px,py)@rho).real
    wins = sum(probs[x,y,a,b] for x,y,a,b in product(range(2),repeat=4) if (a^b)==x*y)
    err = max(np.abs(probs.sum(axis=(2,3))-1).max(),-probs.min(),
              np.abs(np.diff(probs.sum(axis=3),axis=1)).max(),
              np.abs(np.diff(probs.sum(axis=2),axis=0)).max())
    return float(wins/4),probs,float(err)


def read(rho):
    cells = list(conditional(rho))
    combined = sum(v for _,v in cells)
    win,data,err = pointer(combined)
    weights = [np.trace(v) for _,v in cells]
    phase = max(np.linalg.norm(block-p*combined) for (_,block),p in zip(cells,weights))
    # No correction, drop all partners and the final L unconditionally.
    raw = np.einsum("aibjaibj->",rho.reshape(2,2,2,8,2,2,2,8))
    assert abs(raw-1)<EPS
    raw = np.einsum("aibjcidj->abcd",rho.reshape(2,2,2,8,2,2,2,8)).reshape(4,4)
    means = [float(np.trace(k@combined).real) for k in (np.kron(X,Z),np.kron(Z,X),np.kron(Y,Y))]
    pt = combined.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    return dict(win=win,prob=data.tolist(),bare=pointer(raw)[0],
                table=combined.tolist(),weights=[float(t) for t in weights],means=means,
                witness=sum(means),pt=float(np.linalg.eigvalsh(pt).min()),signal=err,
                variation=float(phase))


def trial(depth,mode):
    path,f = travel(depth,mode)
    turn = mode if mode in ("frozen","fresh") else "turn"
    state = flight.gates(3,mode=="renewal",mode=="backward",turn,[(f,f)]*2)
    row = read(state)
    err = row["signal"]
    if mode not in ("frozen","backward"):
        t = 0 if mode in ("renewal","fresh","logged") or (mode=="copy" and depth) else (
            1. if mode=="echo" else (15/16)**depth)
        ideal = (np.eye(4)+t*(np.kron(X,Z)+np.kron(Z,X))+t*t*np.kron(Y,Y))/4
        err = max(err,np.linalg.norm(ideal-row["table"]),abs(row["win"]-.5-t/2**1.5),
                  abs(row["pt"]-(1-2*t-t*t)/4),row["variation"],
                  max(abs(a-1/16) for a in row["weights"]))
    row.update(flags=["state"] if err>EPS else [],error=float(err),
               mode=mode,depth=depth,path=path,visibility=f)
    if row["win"]>.75+EPS:
        # Fixed-horizon midpoint test for Bernoulli wins.
        row["games"]=ceil(2*log(100)/(row["win"]-.75)**2)
    return row


def classical():
    scores = []
    for a,b,c,d in product(range(2),repeat=4):
        scores.append(sum(((a,b)[x]^(c,d)[y])==x*y for x,y in product(range(2),repeat=2))/4)
    wins = [0,0]
    for x,y,common,predrawn in product(range(2),repeat=4):
        for j,copy in enumerate((predrawn,x)):
            a = common
            b = common ^ (copy & y)
            wins[j] += int((a^b)==x*y)
    rates = [n/16 for n in wins]
    return dict(flags=[] if max(scores)==.75 and rates==[.75,1.] else ["classical"],
                scores=scores,independent=rates[0],advance=rates[1])
