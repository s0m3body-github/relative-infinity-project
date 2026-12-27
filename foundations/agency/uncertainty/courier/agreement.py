"""Observer access after the actual simultaneous contacts. High bit first."""
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import numpy as np
from quantum.energy_exchange.assembly.memory.transfer import channel as q, handoff as h

D = Path(__file__).parent


def load(axis,mode):
    if mode=="first":
        rows = json.loads((D/"access.json").read_bytes())["audit"]["access"]
        return {k:rows[str(k)][axis]["general"] for k in range(4)}
    rows = json.loads((D/"joint.json").read_bytes())["audit"]["groups"]
    return {int(k):v for k,v in rows[axis]["plan"]["team"].items()}


def physical(team,axis):
    """Evolve the 16 spin branches independently. Trace out all four spins."""
    spin = h.motion(h.route()[0])
    path = {i:dict(events) for i,events in team.items()}
    end = max(max(row) for row in path.values())
    marker = q.word(axis+"III")
    eye = np.eye(16)
    branches = []
    for z in range(16):
        u = eye
        for t in range(1,end+1):
            u = spin@u
            for i,row in path.items():
                if z>>(3-i)&1 and t in row:
                    u = q.place(q.P[row[t]],[i],4)@u
        branches.append(u)
    cal = [(branches[0].conj().T@branches[1<<i]@marker).trace()/16 for i in range(4)]
    for i,c in enumerate(cal):
        if abs(abs(c)-1)>1e-11:
            raise ValueError("solo control failed")
        for z in range(16):
            if z>>i&1:
                branches[z] *= np.conj(c)/abs(c)
    a = np.stack(branches)/4
    return [(a@((eye+s*marker)/16)).reshape(16,-1)@a.reshape(16,-1).conj().T
            for s in (1,-1)]


def distance(states,subset):
    return float(sum(abs(np.linalg.eigvalsh(q.reduced(states[0]-states[1],subset))))/2)


def flight():
    # The message leaves body 2 at lap 4. Body 3 catches it after wrapping.
    x,y = h.POSITIONS[2:]
    t = ((x-y)%1)/(h.SPEEDS[3]-4)
    if (x+4*t-y-h.SPEEDS[3]*t)%1:
        raise ArithmeticError
    return F(4)+t


def deliver(states,send,wrong=False,erase=False,flip=False):
    """Copy a Z reading locally, transport the bit, correct X at the receiver."""
    controlled = q.place(np.eye(4)[[0,1,3,2]],[2,4],5)
    receive = q.place(np.diag([1,1,1,-1]),[4,3],5)
    swap = q.place(q.X,[4],5)
    rotate = q.place((q.X+q.Z)/np.sqrt(2),[2],4)
    ans = 0.
    for i,state in enumerate(states):
        if wrong:
            state = q.act(state,rotate)
        rho = q.act(np.kron(state,(q.I+q.Z)/2),controlled)
        if flip:
            rho = q.act(rho,swap)
        if erase:
            rho = np.kron(q.reduced(rho,range(4)),q.I/2)
        if send:
            rho = q.act(rho,receive)
        ans += (q.reduced(rho,[3])@(q.I+(-1)**i*q.X)).trace().real/4
    return float(ans)


def summary(states):
    values = {}
    bases = {k:np.linalg.eigh(q.P[k])[1] for k in "XYZ"}
    # All four observers agree on axes in advance. Marginalize unread sites.
    for axes in product("XYZ",repeat=4):
        change = q.tensor(*(bases[k] for k in axes)).conj().T
        values["".join(axes)] = q.act(states[0]-states[1],change).diagonal().real.reshape((2,)*4)
    out = {}
    for size in range(5):
        for sites in combinations(range(4),size):
            rest = tuple(i for i in range(4) if i not in sites)
            tvs = {"".join(k[i] for i in sites):float(abs(v.sum(axis=rest)).sum()/2)
                   for k,v in values.items()}
            out["".join(map(str,sites))] = dict(distance=distance(states,sites),
                        bases=sorted(k for k,tv in tvs.items() if tv>1-1e-10),
                        residual=max(min(abs(tv),abs(tv-1)) for tv in tvs.values()),
                        best=max(tvs.values()))
    return out
