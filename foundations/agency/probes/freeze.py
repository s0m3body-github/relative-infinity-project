"""Certify a fixed polarity controller under simultaneous drift in five probabilities."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import json

from ..receipts.bridge import STATION, H
from ..receipts.use import replay
from ..odds.finance import SCALE, outcomes, encoded
from .station import returns, channels, SELECT
from .router import finish, actions, GATES, window
from .price import payments, game, DEN

RECORDS = json.loads(Path(__file__).with_name("proberouter.json").read_text())["results"]
A = (7,1)


def published(k):
    return RECORDS[k]["single"]


def center(k):
    b = F(int(k[:2]),16)
    return F(published(k)["q"]),b,b,STATION,STATION


@lru_cache(None)
def frozen(k):
    q,b,*_ = center(k)
    program = published(k)["active"]["program"]
    if program[:2]!=["DMU","D"]:
        raise ArithmeticError("hardware")
    table = {}
    for z,_ in outcomes(A,1):
        keys = "DDM" if z==(2,4) else "---"
        if keys!=program[2][str(z)]:
            raise ArithmeticError("unexpected wiring")
        for i,second in enumerate(keys):
            u,v = returns(b,"D")[i]
            for state,_ in outcomes(z,int(second!="-")):
                for j,(s,t) in enumerate(returns(b,second)):
                    table[state,i,second,j] = finish(state,0,0,q,0,u*s,v*t)[2]
    return table


@lru_cache(None)
def cal(label,b,r):
    scale = 32*b.denominator*r.denominator
    if label=="-":
        return ((scale,scale),),scale
    x,y = channels(b)[label]
    pairs = ((1-r,1-r),(r*(1-x),r*(1-y)),(r*x,r*y))
    return tuple(tuple(encoded(x,scale) for x in row) for row in pairs),scale


@lru_cache(None)
def credits(state,rule):
    return tuple(encoded(v,SCALE) for v in replay(state,1,H,0,rule)[:2])


def issue(k,point):
    w,b,c,r,s = point
    left,right = w.denominator-w.numerator,w.numerator
    den = w.denominator*32**2*SCALE*cal("-",b,r)[1]*cal("-",c,s)[1]
    # The competing designer may optimize all terminal decisions and
    # both questions at this particular vertex, without routing by the first mark.
    def branch(a,first,second,active):
        value = 0
        for i,(l,h) in enumerate(cal(first,b,r)[0]):
            key = ("DDM"[i] if a==(2,4) else "-") if active else second
            for state,mass in outcomes(a,int(key!="-")):
                for j,(x,y) in enumerate(cal(key,c,s)[0]):
                    u,v = left*l*x,right*h*y
                    if active:
                        f,g = credits(state,frozen(k)[state,i,key,j])
                        value += mass*(u*f+v*g)
                    else:
                        value += mass*max(u*f+v*g for f,g,_ in actions(state,0,0))
        return value
    active = sum(m*branch(a,"D",None,True) for a,m in outcomes(A,1))
    choices = []
    for first in payments(A,SELECT,1):
        value = 0
        route = {}
        for a,m in outcomes(A,int(first!="-")):
            best,label = max((branch(a,first,g,False),g) for g in payments(a,SELECT,1))
            value += m*best
            route[a] = label
        choices.append((value,first,route))
    value,first,route = max(choices)
    return F(active,den),F(value,den),(first,route)


def box(k,j):
    centerpoint = center(k)
    half = F(1,2**j)
    facts = []
    for signs in product((-1,1),repeat=5):
        point = tuple(x+half*y for x,y in zip(centerpoint,signs))
        if min(point)<0 or max(point)>1:
            raise ArithmeticError("illegal corner")
        a,c,plan = issue(k,point)
        facts.append((a-c,signs,point,a,c,plan))
    minimum = min(facts)
    return dict(flags=[],positive=minimum[0]>0,worst=minimum,corners=[z[0] for z in facts],
                birth=GATES*minimum[0],display=float(GATES*minimum[0]))


def transfer(k):
    windows = {}
    for name in ("1200","1400"):
        q,b,c,r,s = center(name)
        ab = [issue(k,(F(i),b,c,r,s))[0] for i in (0,1)]
        rows = game(A,1,0,0,b,SELECT)[1]
        windows[name] = window((ab[0]-F(x,DEN),ab[1]-F(y,DEN)) for x,y in rows)
    return windows
