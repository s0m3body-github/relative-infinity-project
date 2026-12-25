"""An external finite description of the binary target. Never used as the physical law."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import cos, pi, sqrt
from pathlib import Path
import numpy as np
from ..reflector.batch import run, tests
from . import reliability as cert, reuse, reuse_world as w
from .alignment import pi_bounds
from .isolation_bounds import lag

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("finite-reader-protocol.md","finite-reader-push.json","test_finite_reader.py",
    "reliability.py","isolation_margin.py","isolation_bounds.py","alignment.py","reuse.py","weather.py",
    "reuse_world.py","isolated_world.py","isolation_ode.py","observer-isolation-margin.json",
    "observer-reliability.json")]
FILES.append("simulator/observer_register.py")
PARTS = ["tests","proof","distinguish"]+[f"{mode}-{width}-{n}" for mode in ("direct","words")
                                          for width in (30,45) for n in range(18)]
WORD = "CRRCCRRCR"


def follow(state,word):
    output = ""
    for x in word:
        if x=="R":
            output += "0" if state=="B" else "1"
            state = "A" if state=="A" else "C"
        elif x=="C":
            if state=="C":
                state = "B"
        else:
            raise ValueError(x)
    return state,output


def distinguish():
    traces = dict(A=("A",""),B=("B",""),C=("B","R"))
    assert all(follow(*trace)[0]==state for state,trace in traces.items())
    pairs = {}
    for a,b in combinations(traces,2):
        pairs[a+b] = next((p for p in ("R","C","RR","CR") if follow(a,p)[1]!=follow(b,p)[1]),None)
    return dict(witnesses=pairs,flags=[] if all(pairs.values()) else ["equivalent states"])


def proof():
    # Normalized by sqrt(2). U is close to the ideal disjoint order.
    upper = pi_bounds()[1]
    eps = Q(".31")
    minimum_b = Q(".95")
    k = Q("1.13")
    small = Q(".006")
    rmax = Q(".11")
    tail = Q(".59")
    # P(3/4)=(3/4)(3*pi/4 - sqrt(2)/2). Use sqrt(2)/2>7/10.
    checks = dict(commutator=not cert.uncleared()["flags"],
        b=1-eps**2/2>minimum_b,
        pivot=Q(3,4)*(3*upper/4-Q(".7"))<Q("1.5"),
        entire=3*upper*Q(".86")/4<Q("2.4"),
        negative=(Q("2.4")-Q("1.5"))*upper**3*Q(".11")**3/8<Q(".01"),
        r=1-minimum_b**2/Q("1.01")<rmax,
        lower=1+max(k*rmax,small*eps)<k,
        upper=minimum_b-k*eps>tail,
        launched=minimum_b*tail-eps>0 and (minimum_b*tail-eps)**2>Q(1,48))
    ranges = {}
    for width,delta,tolerance in [(30,Q(".003"),Q(".00775995")),(45,Q(".0002"),Q(".0006074"))]:
        limit = k*upper*delta/(2*(1-delta))
        checks[str(width)] = limit<small and 2*limit*limit<tolerance**2
        ranges[str(width)] = dict(normalized_upper=float(limit),required=float(tolerance))
    return dict(conditions=checks,cleared=ranges,
                launch_lower=float(2*(minimum_b*tail-eps)**2),
                flags=[p for p,v in checks.items() if not v])


def setup(n,width):
    return (.99 if n<=9 else 1.01, width*.001*(1 if n==0 else -1),
            .003 if width==30 else .0002)


def words(n,width):
    gain,eta,delta = setup(n,width)
    d = lag(n,gain,eta)
    u = [reuse.contact(d-s) for s in (.001,-.001)]
    low,high,seen = 2.,0.,0
    faults = []
    pending = [("",0.,0,0)]
    while pending:
        prefix,h,i,j = pending.pop()
        seen += 1
        if len(prefix)==10:
            continue
        _,c = follow("B" if n else "A",prefix+"R")
        _,z,y = u[i%2] @ (1.,h,0.)
        action = float(2*y*y)
        if c[-1]=="1":
            low = min(low,action)
        else:
            high = max(high,action)
        if (action>1/24)!=(c[-1]=="1") or not -1.13<=z<=.006:
            faults.append(prefix+"R")
        speed = 1+(-1)**j*delta
        pending.extend([(prefix+"R",float(z),i+1,j),
                        (prefix+"C",h*cos(pi/(2*speed)),i,j+1)])
    return dict(prefixes=seen,on_lower=low,off_upper=high,flags=faults)


def build(n,width):
    gain,eta,delta = setup(n,width)
    case = dict(w.config("read-0"),n=n,gain=gain,eta=eta,
                feed=[sqrt(2)]*5,speeds=[None]*5)
    (x,p,m,z,e),log = w.scene(case)
    for i,(s,c,t) in enumerate(log["reads"]):
        x[[s,c]] += (-1)**i*.001
    # C before read 1, two between reads 2 and 3, one between 4 and 5.
    times = (142,238,245,366)
    speeds = np.array([1+(-1)**j*delta for j in range(len(times))])
    edges = [(4,w.R,len(x)+j,2) for j in range(len(times))]
    return (np.r_[x,12.-np.array(times)*speeds],np.r_[p,speeds],np.r_[m,np.ones(4)],
            np.vstack((z,np.zeros((4,4),complex))),np.vstack((e,edges))),log


def direct(n,width):
    state,log = build(n,width)
    times = np.array(log["times"])
    y = w.direct.integrate(state,times)
    x,p,m,z,edges = state
    # Inspect all quiet cuts and each late speed after the whole experiment.
    clearance = min(float(np.min(abs(y[:,i,0]-y[:,j,0]))) for _,i,j,_ in edges)
    v = [float(y[7+4*j,t,1].real) for j,(_,_,t) in enumerate(log["reads"])]
    desired = follow("B" if n else "A",WORD)[1]
    err = max(max(abs(speed-int(bit)/3),abs(speed-y[-1,t,1]))
              for speed,bit,(_,_,t) in zip(v,desired,log["reads"]))
    # At clear cuts all interaction energies vanish.
    def totals(data):
        a = np.sum(abs(data[:,2:])**2)
        return np.array([a+np.sum(data[:,1].real**2/(2*m)),sum(data[:,1].real),a])
    base = totals(np.column_stack((x,p,z)))
    delta = np.max([abs(totals(frame)-base) for frame in y],axis=0)
    quiet = y[2:,w.R,1]
    checks = dict(speed=err<1.e-5,clearance=clearance>=1,
                  reference=np.max(abs(quiet))<5.e-7,budget=np.all(delta<[2.e-5,1.e-9,1.e-8]),
                  old=np.max(abs(y[1:3,w.O]-[0,0,1,0,0,0]))<1.e-7,
                  new=np.max(abs(y[3:,w.O]-[0,0,.5,sqrt(.75),0,0]))<1.e-7,
                  outward=np.min(y[1:,w.B,1].real)>0)
    return dict(word=WORD,target=v,expected=desired,max_error=float(err),peak_at_cuts=delta.tolist(),
                clearance=clearance,flags=[k for k,v in checks.items() if not v])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_finite_reader")
    if part=="proof":
        return proof()
    if part=="distinguish":
        return distinguish()
    mode,width,n = part.split("-")
    return (direct if mode=="direct" else words)(int(n),int(width))


def review(rows):
    a = [z for p,z in rows.items() if p.startswith("words")]
    b = [z for p,z in rows.items() if p.startswith("direct")]
    return dict(prefixes=sum(z["prefixes"] for z in a),on_lower=min(z["on_lower"] for z in a),
                off_upper=max(z["off_upper"] for z in a),histories=len(b),
                maximum_speed_error=max(z["max_error"] for z in b),
                peak_at_cuts=np.max([z["peak_at_cuts"] for z in b],axis=0).tolist(),
                flags=[p for p in PARTS if rows[p]["flags"]])


if __name__=="__main__":
    run("observer-finite-reader",PARTS,FILES,evaluate,review)
