"""Design a controller from calibration. Execution lives in world.py."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache

from ..retention import loan
from ..retention.flight import Receiver


@dataclass(frozen=True)
class Route:
    t: int
    distance: int
    source: str = "visit"
    turn: F | None = None
    s: F = F(1)
    retention: F = F(15,16)
    budget: int | None = None
    fee: int = 1
    write: int = 0
    destructive: bool = True

    def __post_init__(self):
        if not 0<=self.distance<=self.t or self.source not in ("visit","replay","copy"):
            raise ValueError("unreachable preparation")
        if self.turn is not None and not -1<=self.turn<=1:
            raise ValueError("correlation")
        if not (0<=self.s<=1 and 0<=self.retention<=1 and self.window>=0):
            raise ValueError("invalid transport")
        if self.write not in (0,1) or self.fee not in (1,2) or self.fee+self.write>2:
            raise ValueError("price")
        if self.write and self.source!="copy":
            raise ValueError("write fee without copy")

    @property
    def leg(self):
        return 0 if self.source=="copy" else self.distance

    @property
    def window(self):
        return 2*self.distance if self.budget is None else self.budget

    @property
    def p(self):
        return (1-F(7,8)**self.t)/2

    @property
    def response(self):
        h = F(0) if self.source=="replay" else self.retention**(self.t+self.leg)
        return h if self.turn is None else h*self.turn

    @property
    def success(self):
        return self.s**(2*self.leg) if 2*self.leg<=self.window else F(0)


def optimize(z,route,mode="optional"):
    """Maximize conditional correct delivery. Do not select on unobserved polarity."""
    if mode not in ("skip","force","optional"):
        raise ValueError(mode)
    rows = loan.incoming(z)
    total = sum(sum(w[:2]) for w in rows.values())
    p = route.p
    chance = route.success
    h = route.response
    rotated = route.turn is not None
    scale = 32*h.denominator*(1+rotated)*chance.denominator
    e = 4-route.write

    @lru_cache(None)
    def decide(w):
        goal,live,rule = loan.action(e,w)
        keep = (goal*scale,0,live*scale),(rule,)
        if mode=="skip":
            return keep
        i,j,x,y = w
        if rotated:
            # Unknown fair reversal. Actuator polarity is now fair even
            # conditional on the old history and task correctness.
            i,j,x,y = i+j,i+j,x+y,x+y
        answers = [loan.action(e-route.fee,(u*i,v*j,u*x,v*y)) for u,v in loan.probe(h)]
        paid = (sum(r[0] for r in answers)*chance.numerator,-sum(w[:2])*scale,
                sum(r[1] for r in answers)*chance.numerator),tuple(r[2] for r in answers)
        return paid if mode=="force" or paid[0]>keep[0] else keep

    def decoder(bank):
        mass = [i+j for i,j,_,_ in bank]
        pair_scores = {}
        best = None
        for match in loan.PAIRS:
            for i,j in match:
                if (i,j) not in pair_scores:
                    pair_scores[i,j] = decide(tuple(map(sum,zip(bank[i],bank[j]))))
            choices = [pair_scores[k] for k in match]
            pairs = [(i,j) if mass[i]>=mass[j] else (j,i) for i,j in match]
            result = tuple(map(sum,zip(*(r[0] for r in choices))))+(-sum(mass[j] for i,j in pairs),)
            if best is None or result>best[0]:
                best = result,pairs,[r[1] for r in choices]
        return best

    best = None
    for code in loan.ENCODERS:
        sectors = [decoder(loan.cells(rows,a,code,p)) for a in loan.BITS]
        combined = tuple(map(sum,zip(*(s[0] for s in sectors))))
        if best is None or combined>best[0]:
            best = combined,code,sectors
    (goal,cost,live,out),code,sectors = best
    event = F(total,2*loan.D**2*z.denominator)
    den = total*p.denominator*scale
    score = F(goal,16*loan.D*den)
    policy = dict(code=code,maps=[v[1] for v in sectors],rules=[v[2] for v in sectors],
                  score=score,alive=F(live,loan.D*den),event=event,births=event*score,
                  paid=F(-cost,den),export=F(-out,total*p.denominator))
    if sorted(loan.permutation(policy))!=list(range(12)):
        raise ArithmeticError("non-invertible arrival")
    Receiver(policy)
    return policy
