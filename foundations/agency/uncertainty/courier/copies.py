"""Locate backup copies, verify fast orbits and count disturbance opportunities."""
import numpy as np
from . import speed as s, replace as r
from .replace import q,b


def visible(row,meter):
    out = {}
    for j,(sign,word) in enumerate(row):
        subset = "".join(str(i) for i,x in enumerate(word) if x!="I")
        if j and meter[0]=="-":
            sign = -sign
        out.setdefault(subset,[]).append(("+" if sign==1 else "-")+word)
    return out


def attenuation(edges,reading):
    # Propagate the observable backwards across all the ideal contacts.
    word = reading[1:]
    count = 0
    for _ in range(12):
        for i,k in reversed(edges):
            count += int(word[i] in "XY")+int(word[k] in "XY")
            # Inverse two-letter substitution, with phase immaterial.
            a,c = inverse[word[i],word[k]]
            word = word[:i]+a+word[i+1:k]+c+word[k+1:]
    return count,word


inverse = {b.passage.pair(a,c)[1:]:(a,c) for a in b.AXES for c in b.AXES}


def follow(v,x,meter):
    edges = b.grid(v,x)
    if not edges:
        raise ValueError("empty")
    u = r.movement(edges)
    mixed = q.tensor(np.eye(8)/8,r.pointer(meter))
    change = q.tensor(q.X/2,mixed)
    plus = q.tensor((q.I+q.X)/2,mixed)
    where = {}
    worst = 0.
    fr = b.frames(edges,meter[1])
    power = np.eye(32)
    for t,terms in enumerate(fr,1):
        power = u@power
        where[str(t)] = visible(terms,meter)
        expected = sum((1 if label[0]=="+" else -1)*q.word(label[1:])
                       for group in where[str(t)].values() for label in group)/32
        actual = q.act(change,power)
        worst = max(worst,np.linalg.norm(expected-actual))
    local = q.reduced(q.act(np.kron(q.BELL,mixed),np.kron(q.I,power)),[0,1])
    bell = float(np.trace(q.BELL@local).real)
    simultaneous = all(k in where["12"] for k in ("0","4"))
    counts = None
    if simultaneous:
        out = {k:labels[0] for k,labels in where["12"].items()}
        corr = []
        for site in ("0","4"):
            label = out[site]
            corr.append(q.word(label[1:])*(1 if label[0]=="+" else -1))
        # A second perfect record dephases the home channel. Its uncorrected
        # overlap also depends on the polarity of the home X reading.
        if out["0"][1]!="X":
            raise ValueError("the selected home comparison uses X")
        worst = max(worst,abs(bell-(.5 if out["0"][0]=="+" else 0.)))
        for sign in (-1,1):
            rho = q.act(plus-(1-sign)*change,power)
            expected = (np.eye(32)+sign*corr[0])@(np.eye(32)+sign*corr[1])/32
            worst = max(worst,np.linalg.norm(rho-expected))
        joint = "+"+out["0"][1:5]+out["4"][-1]
        counts = [attenuation(edges,y) for y in (out["0"],out["4"],joint)]
        if {word for _,word in counts}!={"XIIII","XIII"+meter[1],"IIII"+meter[1]}:
            raise ArithmeticError("wrong source terms")
    return dict(flags=[] if worst<1e-9 else ["matrix"],velocity=v,x=str(x),meter=meter,
                gates=len(edges),bell=bell,where=where,counts=counts,error=float(worst))


def period_check(v,x):
    """No sweep compression. Track all ten signed generators through every hit."""
    base = 6+(v-6)%s.L if v>5 else -((-v)%s.L)
    k = (abs(v-base)//s.L)%s.M
    flow = s.sector(base,x)[k]
    probes = np.array([4**j*a for j in range(5) for a in (1,3)])
    z = probes
    edges = b.grid(v,x)
    for edge in edges:
        z = s.hit(*edge)[z]
    return dict(flags=[] if np.array_equal(flow[probes],z) else ["period"],
                velocity=v,base=base,cycles=k,meetings=len(edges),x=str(x))
