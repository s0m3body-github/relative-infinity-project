"""Offline dynamic programming. Only the resulting local transition table runs online."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd

DEN = 2048
REST = 1792
WAIT,ACT,TEST = range(3)


@lru_cache(None)
def kernel(kind,sense,keep,mode):
    """Integer live masses in the two static signs and the redrawn environment."""
    if kind==WAIT:
        return (("-", (REST,)*3),)
    if kind==ACT:
        rows = [("C",28,28)]
        if keep:
            rows += [("M",112,14),("J",98,0)]
        else:
            rows += [("L",210,14)]
        factor = 8
    elif kind==TEST:
        rows = [("C",32,32)]+{
            "full":[("M",112,14),("J",98,0),("D",14,210)],
            "hit":[("N",126,224),("J",98,0)],
            "life":[("L",210,14),("D",14,210)],
            "mute":[("N",224,224)],
        }[mode]
        factor = 7
    else:
        raise ValueError(kind)
    return tuple((label,(v*factor,u*factor,(u+v)*factor//2) if sense else
                  (u*factor,v*factor,(u+v)*factor//2)) for label,u,v in rows)


def prior(p):
    return p.numerator,p.numerator,2*(p.denominator-p.numerator)


def condition(state,weights):
    a,b,c = state
    x,y,z = weights
    a,b,c = a*x,b*y,c*z
    g = gcd(a,b,c) or 1
    return a//g,b//g,c//g


def mix(v,p):
    return (v[0]+v[1])*p/2+v[2]*(1-p)


class Plan:
    def __init__(self,keep=True,mode="full"):
        self.keep,self.mode = keep,mode
        self.memo = {}

    def solve(self,h,k,state):
        """Conditional scores share denominator DEN**h. A tie favours waiting."""
        if not h:
            return (1,1,1),WAIT,0
        key = h,k,state
        if key in self.memo:
            return self.memo[key]
        a,b,c = state
        if a+b==0:
            return (REST**h,)*3,WAIT,0
        x,y,z = self.solve(h-1,k,state)[0]
        best = x*REST,y*REST,z*REST
        score = a*best[0]+b*best[1]+c*best[2]
        rule = WAIT,0
        for kind in ((ACT,TEST) if k else (ACT,)):
            for sense in (0,1):
                u = v = r = 0
                for _,weights in kernel(kind,sense,self.keep,self.mode):
                    sub = condition(state,weights)
                    x,y,z = self.solve(h-1,k-(kind==TEST),sub)[0]
                    u += weights[0]*x
                    v += weights[1]*y
                    r += weights[2]*z
                worth = a*u+b*v+c*r
                if worth>score:
                    best,score,rule = (u,v,r),worth,(kind,sense)
        self.memo[key] = best,*rule
        return self.memo[key]

    def vector(self,h,p,k=0):
        return tuple(F(x,DEN**h) for x in self.solve(h,k,prior(p))[0])

    def score(self,h,p,k=0):
        return mix(self.vector(h,p,k),p)

    def compile(self,h,p,k=0):
        """Fold states with identical commands and future local transitions."""
        levels = [[] for _ in range(h)]
        @lru_cache(None)
        def emit(t,stock,state):
            if t==0:
                return 0
            _,kind,sense = self.solve(t,stock,state)
            row = (kind,sense,{s:emit(t-1,stock-(kind==TEST),condition(state,w))
                              for s,w in kernel(kind,sense,self.keep,self.mode)})
            level = levels[h-t]
            if row not in level:
                level.append(row)
            return level.index(row)
        if emit(h,k,prior(p)):
            raise ArithmeticError("initial cell")
        return levels


def threshold(h,keep):
    """Follow exact supporting lines down to the last tie with passive receipt."""
    p = F(1)
    passive = REST**h
    witness = None
    steps = 0
    while True:
        steps += 1
        left,right,reset = Plan(keep).solve(h,0,prior(p))[0]
        gain = left+right-2*passive
        loss = 2*(passive-reset)
        if p*gain<=(1-p)*loss:
            return (p if witness else None),witness,steps
        if loss<=0 or gain<=0:
            raise ArithmeticError("unpriced experiment")
        witness = (left,right,reset)
        p = F(loss,gain+loss)
