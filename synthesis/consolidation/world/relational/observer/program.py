"""An isolated predictor. Every W carries the same row of physical constants.

Arrays enumerate identical experiments at alternative stops. Only the audit
compares with an input label, stop number or reference decision.
"""
from math import sin,cos,pi,sqrt
import numpy as np
from scipy.integrate import solve_ivp
from ..reflector.batch import run, tests
from . import courier as c, queries, tandem, isolation_ode

HERE = c.HERE
FILES = c.FILES+[HERE/f for f in ("courier.py","test_program.py","program-protocol.md",
    "program-push.json","observer-courier.json","observer-queries.json")]
H = 3072
N = c.N
ALPHA = 2*pi/27
MID = 10.41074
BASE = pi/2-ALPHA*(9+.25)
THRESHOLD = cos(ALPHA*(.25-.1*cos(pi*MID/180)))**2
MASS = (8/3)*THRESHOLD
# Fixed order of each sender's two modes at fabrication, independent of input.
ORIENT = np.array([[1-2*(((j^(j>>1))>>k)&1) for k in range(9)] for j in range(N)])
W = np.array([float(w)/2 for w in c.GS])
PARTS = ["tests","adverse"]+[f"{s}-{i}" for s in ("train","replay") for i in range(48)]


def isolated(sample):
    angles = np.zeros(9)
    for j,k,sign,_ in c.layout("gray"):
        incoming = c.ratio(sample,c.G[j-1])
        if incoming>1:
            angles[k] += sign*pi/2
    return np.cos(angles)**2-np.sin(angles)**2


def advance(horizon):
    # The sampler is gone. The incoming W packet is always the same.
    x = np.full(N,sqrt(.1)*cos(pi/90))
    y = np.full(N,-sqrt(.1)*sin(pi/90))
    a,b = np.cos(pi*W/9),np.sin(pi*W/9)
    out = np.empty((N,horizon+1))
    out[:,0] = x*x-y*y
    for j in range(horizon):
        x,y = a*x-b*y,b*x+a*y
        out[:,j+1] = x*x-y*y
    return out


def read(stored,states):
    # The ten simultaneous rotations of each stop probe commute.
    return BASE+ALPHA*((ORIENT@stored)[:,None]+states)


def target(populations):
    # Each scattered tag contributes one complete quarter-turn if it
    # reaches the common target. Two simultaneous tags cancel the answer.
    launched = populations>THRESHOLD
    return np.rint(np.sin(pi/2*np.sum(launched,axis=0))**2).astype(int)


def reference(r):
    f = queries.ordered(1024)[r]
    return np.fromiter((int(queries.c.bit(f.numerator,f.denominator,j))
                        for j in range(H+1)),dtype=int)


def verify(r,states):
    phase = read(isolated(c.GS[r]),states)
    pop = np.sin(phase)**2
    answer = target(pop)
    # From here on only the audit sees the rank and the reference.
    ref = reference(r)
    count = int((pop>THRESHOLD).sum())
    actual = pop[r].copy()
    pop[r] = 0.
    alt = float(pop.max())
    n = int(np.argmin(abs(actual-THRESHOLD)))
    d = abs((20*np.arange(H+1)*float(c.GS[r])+176)%360-180)
    passed = actual[actual>THRESHOLD]
    failed = actual[actual<=THRESHOLD]
    wait = max(c.barrier.duration(1.,float(z/THRESHOLD-1))
               for z in [passed.min(),failed.max(),alt])
    bad = np.flatnonzero(answer!=ref)
    return dict(rank=r,stops=len(ref),launches=count,near=n,margin=float(abs(actual[n]-THRESHOLD)),
                mismatch_margin=THRESHOLD-alt,slowest=float(wait),angular=float(np.min(abs(d-MID))),
                failed=bad.tolist(),flags=[] if len(bad)==0 and count==int(sum(ref))
                and alt<THRESHOLD and wait<32 and min(abs(d-MID))>4.e-5 else ["selection"])


def endgame(phase):
    # Direct reciprocal equations for the closest match, including its
    # stationary tag, common target and output driver. Start at time +1.
    m = np.array([MASS,MASS,4/3,4/3])
    z = np.zeros((4,4),complex)
    z[0,:2] = cos(phase),sin(phase)
    z[1,2],z[2,2] = sqrt(4.5),1.
    e = np.array([(3,0,1,0),(0,1,2,2),(3,2,3,2)],dtype=np.int64)
    state = np.column_stack(([-1,-10,-64,35],[-MASS,0.,0.,-4/3],z))
    a = solve_ivp(isolation_ode.rhs,(1.,130.),state.ravel(),args=(m,e),
                  method="DOP853",max_step=.12,rtol=3.e-13,atol=3.e-15,
                  t_eval=[9.,41.,92.,115.,130.])
    if not a.success:
        raise ArithmeticError(a.message)
    y = a.y.T.reshape((-1,4,6))
    initial = tandem.budget(state,m,e)
    err = np.max(np.abs([tandem.budget(f,m,e)-initial for f in y]),axis=0)
    return dict(target=(y[-2:,2,1].real/m[2]).tolist(),pop=float(abs(y[2,2,5])**2),
                tag=float(y[1,1,1].real/MASS),residual=err.tolist(),
                clear=float(abs(y[1,0,0]-y[1,1,0])))


def replay(r,states):
    ref = reference(r)
    # Independent sequence of pair rotations on the matching row.
    pivots = ORIENT[r]*isolated(c.GS[r])
    data = []
    for label in (0,1):
        ids = np.flatnonzero(ref==label)
        n = int(ids[np.argmin(abs(np.cos(ALPHA*(.25-states[r,ids]))**2-THRESHOLD))])
        phasor = np.exp(1j*BASE)
        for value in [*pivots,states[r,n]]:
            phasor *= np.exp(1j*ALPHA*value)
        a = endgame(float(np.angle(phasor)))
        ok = (max(abs(v+label) for v in a["target"]+[a["tag"]])<1.e-5
              and abs(a["pop"]-label)<1.e-4 and a["clear"]>1 and
              a["residual"][0]<2.e-5 and max(a["residual"][1:])<1.e-8)
        data.append(dict(n=n,expected=label,ok=ok,**a))
    return dict(rank=r,checks=data,flags=[z["n"] for z in data if not z["ok"]])


def adverse():
    states = advance(H)
    quiet = target(np.sin(read(np.ones(9),states))**2)
    blank = target(np.sin(read(isolated(c.GS[-1]),states[:,:1]))**2)
    true = reference(N-1)
    first = np.flatnonzero(quiet!=true)
    second = np.flatnonzero(blank[0]!=true)
    return dict(disconnected=first.tolist(),no_writes=second.tolist(),
                flags=[] if len(first) and len(second) and np.array_equal(quiet,reference(0)) else ["controls"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_program")
    if part=="adverse":
        return adverse()
    op,i = part.split("-")
    states = advance(H)
    work = verify if op=="train" else replay
    trials = [work(r,states) for r in range(int(i),N,48)]
    return dict(trials=trials,flags=[z["rank"] for z in trials if z["flags"]])


def review(rows):
    a,b = [[t for k,v in rows.items() if k.startswith(op) for t in v["trials"]]
           for op in ("train","replay")]
    cases = [z for r in b for z in r["checks"]]
    return dict(histories=sum(z["stops"] for z in a),launches=sum(z["launches"] for z in a),
                tightest=min(a,key=lambda z:z["margin"]),off=min(z["mismatch_margin"] for z in a),
                angle=min(z["angular"] for z in a),delay=max(z["slowest"] for z in a),mass=MASS,
                checks=len(cases),budget=np.max([z["residual"] for z in cases],axis=0).tolist(),
                max_velocity=max(abs(v+z["expected"]) for z in cases for v in z["target"]+[z["tag"]]),
                flags=[] if all(sorted(t["rank"] for t in z)==list(range(N)) for z in (a,b)) else ["coverage"])


if __name__=="__main__":
    run("observer-program",PARTS,FILES,evaluate,review)
