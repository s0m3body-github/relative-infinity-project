"""Check both signs of the lifetime inequality with a common nonnegative transition."""
from fractions import Fraction as F
from .body import table
from .channel import tv
from .tail import STATES,back,mul
from .reserve import rest,shadow

ALL = [(e,m) for e in range(1,7) for m in range(1,7)]


def compare(rows,d,eta,gate):
    idle,active,joint = rows
    if not gate and eta:
        raise ValueError("ceiling to even energy requires the old idle law")
    variation = tv(d)
    states = ALL if gate else STATES
    kernel = {s:rest(s,eta) for s in ALL}
    b = {s:table(s)[0] for s in ALL}
    u = {s:table(s)[1]-b[s] for s in ALL}
    if not gate:
        for e,m in STATES:
            if any(x<y for x,y in zip(table((e,m)),table((e-1,m)))):
                raise ArithmeticError("terminal monotonicity")
    value = {}
    lo = hi = None
    j = 16
    for i in range(97):
        value[i] = (sum(p*b[s] for s,p in active.items())-sum(p*b[s] for s,p in idle.items())
                    +variation*sum(p*u[s] for s,p in joint.items()))
        if i==j:
            if any(u[s] and not b[s] for s in states):
                raise ArithmeticError("infinite ratio")
            ratios = [u[s]/b[s] for s in states if b[s]]
            lo,hi = min(ratios),max(ratios)
            if not all(b[s]>0 for s in ((6,4),(4,6))):
                raise ArithmeticError("terminal cycle")
        b,u = back(kernel,b),back(kernel,u)
    # For the unguarded comparison round the active bank UP after the pilots.
    # This relaxation can only help it, and can certify only a loss.
    if not gate:
        active,joint = shadow(active),shadow(joint)
    loss = {s:idle.get(s,F(0))-active.get(s,F(0)) for s in states}
    credit = {s:variation*joint.get(s,F(0)) for s in states}
    conclusion = "unresolved"
    cycle = ((6,4),(4,6))
    if not all(kernel[s][cycle[1-i]]>0 for i,s in enumerate(cycle)):
        raise ArithmeticError("cycle")
    for k in range(97-j):
        l = [loss.get(s,0)-hi*credit.get(s,0) for s in states]
        r = [lo*credit.get(s,0)-loss.get(s,0) for s in states]
        if min(l)>=0 and any(l[states.index(s)]>0 for s in cycle):
            conclusion = "loss"
        if gate and min(r)>=0 and any(r[states.index(s)]>0 for s in cycle):
            conclusion = "gain"
        if conclusion!="unresolved":
            if any((v if conclusion=="gain" else -v)<=0 for n,v in value.items() if n>=k+j):
                raise ArithmeticError("tail against scan")
            break
        loss,credit = mul(loss,kernel),mul(credit,kernel)
    wins = [i for i,v in value.items() if v>0]
    return dict(conclusion=conclusion,after=k+j if conclusion!="unresolved" else None,
                wins=len(wins),first=wins[0] if wins else None,last=wins[-1] if wins else None,
                changes=[i for i in range(1,97) if (value[i]>0)!=(value[i-1]>0)],
                at={i:value[i] for i in (0,1,39,40,41,96)})
