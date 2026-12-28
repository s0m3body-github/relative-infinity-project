"""Two objectives at a fixed incoming record. No revision of the latch in transit."""
from fractions import Fraction as F
from functools import lru_cache

from ..lifetime.forward import visible
from ..lifetime.mark import RULES
from ..lifetime.cell import D

BASE = F(8,9)
MODES = {"wait":(F(7,8),F(7,8)), "hit":(F(119,128),F(63,128)),
         "both":(F(15,16),F(1,16))}
CUTS = (F(0),F(65,6664),F(113,952),F(1,2))


@lru_cache(None)
def programs(m):
    # Set the existing estimate to zero by relabelling. Evaluate the same rule
    # at both physical actuator orientations, before applying any outcome weights.
    def scores(rule):
        return tuple(F(sum(sum(visible(6,4,m,k,14,op).values()) for op in rule),D)
                     for k in (0,1))
    return tuple(map(scores,RULES))


def point(p,z,pair,opposite=False):
    a,c = pair
    i,j = a+(c-a)*z,c+(a-c)*z
    survival = p*i+(1-p)*j
    correct = (15*p*i+(1-p)*j)/16
    return survival, survival-correct if opposite else correct


def at(p,z,name):
    return point(p,z,MODES[name])


def audit(m,p):
    pairs = set(programs(m))
    cloud = {point(p,0,t,inv) for t in pairs for inv in (0,1)}
    wait,hit,both = [at(p,0,k) for k in MODES]
    flags = []
    if not set(MODES.values())<=pairs or max(cloud)!=max(wait,hit,both):
        flags.append("attainment")
    if max(j for s,j in cloud)!=max(j for s,j in (wait,hit,both)):
        flags.append("task")
    out = dict(flags=flags,belief=p,wait=wait,hit=hit,both=both,life=max(cloud),
               task=max((j,s) for s,j in cloud)[::-1])
    if F(7,8)<=p<F(55,56):
        slope = (both[1]-hit[1])/(hit[0]-both[0])
        height = max(j+slope*s for s,j in cloud)
        share = (hit[0]-wait[0])/(hit[0]-both[0])
        out.update(price=slope,height=height,mix=share,floor=height-slope*wait[0])
        if height!=hit[1]+slope*hit[0] or max(cloud)!=hit:
            flags.append("support")
    if p==BASE:
        out["deterministic"] = max(j for s,j in cloud if s>=wait[0])
        if out["deterministic"]!=hit[1]:
            flags.append("deterministic")
    return out


def reversal(m):
    pairs = set(programs(m))
    flags,changes = [],[]
    for sign in (False,True):
        for low,high,mode in zip(CUTS,CUTS[1:],("both","hit","wait")):
            plan = MODES[mode][::-1] if sign else MODES[mode]
            for z0 in (low,high):
                z = 1-z0 if sign else z0
                best = max(point(BASE,z,t)[1] for t in pairs)
                if plan not in pairs or point(BASE,z,plan)[1]!=best:
                    flags.append(["region",z])
    for z in CUTS:
        best = max(point(BASE,z,t)[1] for t in pairs)
        tied = sorted({point(BASE,z,t)[0] for t in pairs if point(BASE,z,t)[1]==best})
        changes.append(dict(z=z,best=best,survival=tied))
    if at(BASE,F(107,1666),"both")[1]!=at(BASE,0,"wait")[1]:
        flags.append("frozen")
    return dict(flags=flags,records=changes,rules=len(programs(m)))
