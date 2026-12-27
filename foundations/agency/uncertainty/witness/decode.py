"""Two local output spins. Propagate their observables through literal gates."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import floor
import json
import numpy as np
from . import readout as r
from .readout import h,q

# Bodies 0..3, isolated reference 4, blanks 5 and 6. Only the changing
# address bit needs to leave each three-spin register for this fault.
EVENT = {(t,i):7+2*(t-1)+j for t,pair in enumerate(r.EDGES*12,1) for j,i in enumerate(pair)}
W = json.loads((r.D/"history.json").read_bytes())["results"]
EARLY = [W[k+"15"]["first"] for k in "ZX"]
LATE = [W[k+"15"]["final"] for k in "ZX"]
TAKE = sorted({(t,i) for p in EARLY+LATE for t,i,w in p["word"]})
STORE = {key:319+j for j,key in enumerate(TAKE)}


def collect():
    # Wait until lap 1 or 12 has ended. The next local passage at x=0
    # exchanges the appropriate slot with an installed receiving blank.
    out = []
    for t,i in TAKE:
        ready = 1 if t<=13 else 12
        pos,v = h.POSITIONS[i],h.SPEEDS[i]
        delivery = F(floor(pos+ready*v)+1-pos,v)
        assert ready<delivery<=ready+1 and (pos+delivery*v)%1==0
        out.append((str(delivery),t,i,STORE[t,i]))
    return out


@lru_cache(None)
def adjoint(name):
    """Identify each small gate's signed output directly from dense matrices."""
    gates = {"H":(q.X+q.Z)/np.sqrt(2),"Z":q.Z,"G":q.gate(),"inv":q.gate().conj().T,
             "swap":np.eye(4)[[0,2,1,3]]}
    for b in "XYZ":
        gates["C"+b] = q.tensor((q.I+q.Z)/2,q.I)+q.tensor((q.I-q.Z)/2,q.P[b])
    m = gates[name]
    words = {w:q.word(w) for w in product("IXYZ",repeat=1 if len(m)==2 else 2)}
    lookup = {}
    for w,op in words.items():
        a = m.conj().T@op@m
        sign,k = next((s,z) for z,v in words.items() for s in (-1,1)
                      if np.linalg.norm(s*v-a)<1e-12)
        lookup[w] = sign,k
    return lookup


def orbit():
    for t,pair in enumerate(r.EDGES*12,1):
        yield ("G",pair)
        for i in pair:
            yield ("CZ",(i,EVENT[t,i]))


def read_into(marker,lines,transpose=False):
    # A logical CNOT into a zero blank, followed by a CNOT in reverse.
    for j,item in enumerate(lines):
        if not j:
            yield "H",(marker,)
        if item["sign"]<0:
            yield "Z",(marker,)
        for t,i,w in item["word"]:
            if transpose and w=="Y":
                yield "Z",(marker,)
            yield "C"+w,(marker,STORE[t,i])
        if not j:
            yield "H",(marker,)


def network(mode):
    gates = list(orbit())
    if mode.startswith("reverse"):
        if mode=="reverse-copy":
            # Keep one escaped X prediction. The blank is initially zero.
            load = [("swap",(EVENT[t,i],j)) for _,t,i,j in collect() if t<=13]
            gates.extend(load)
            gates.extend(read_into(5,EARLY[1:]))
            gates.extend(reversed(load))
        gates.extend(("inv" if k=="G" else k,a) for k,a in reversed(list(orbit())))
        return gates
    if mode=="classical":
        gates.extend(("dephase",(i,)) for i in EVENT.values())
    if mode.startswith("miss"):
        gates.append(("drop",(EVENT[TAKE[int(mode[4:])]],)))
    if mode.startswith("mark"):
        gates.append(("dephase",(EVENT[TAKE[int(mode[4:])]],)))
    gates.extend(("swap",(EVENT[t,i],j)) for _,t,i,j in collect())
    if mode=="flip":
        gates.append(("Z",(STORE[TAKE[-1]],)))
    gates.extend(read_into(5,EARLY,mode=="transpose"))
    gates.extend(read_into(6,LATE,mode=="transpose"))
    return gates


def mean(ops,observable):
    word = ["I"]*(319+len(TAKE))
    for k,x in observable.items():
        word[k] = x
    sign = 1
    for name,ids in reversed(ops):
        current = tuple(word[i] for i in ids)
        if name in ("drop","dephase"):
            if current[0] in ("XY" if name=="dephase" else "XYZ"):
                return 0
            continue
        if not any(w!="I" for w in current):
            continue
        phase,new = adjoint(name)[current]
        sign *= phase
        for i,a in zip(ids,new):
            word[i] = a
    # Initial entanglement 0,4. The three spectator spins are maximally mixed.
    if word[0]!=word[4] or any(x!="I" for x in word[1:4]):
        return 0
    if any(w in "XY" for w in word[5:7]+word[319:]):
        return 0
    if any(w in "XZ" for w in word[7:319]):
        return 0
    return sign*(-1)**(int(word[0]=="Y")+word[7:319].count("Y"))


def swaps(mode):
    ops = network(mode)
    def bell(a,b):
        return [(1 if w!="Y" else -1,{a:w,b:w}) for w in "IXYZ"]
    def score(pairs):
        return sum(s*mean(ops,w) for s,w in pairs)/len(pairs)
    one,two = bell(4,5),bell(0,6)
    return dict(early=score(one),late=score(two),home=score(bell(4,0)),
                copy_X=mean(ops,{4:"X",5:"Z"}),
                joint=score([(s*t,{**x,**y}) for s,x in one for t,y in two]),
                order=[mean(ops,{4:w,5:w}) for w in "XYZ"],
                receiver=[mean(ops,{0:w,6:w}) for w in "XYZ"],gates=len(ops))
