"""One bit in the receiver. The evaluator selects disturbances externally."""
from fractions import Fraction as F

from ..receipts.bridge import transit, H, STATION
from ..receipts.use import replay
from .station import tickets, observed, INPUT
from .freeze import center, A


def question(reserves,bit):
    return ("M" if bit else "D") if reserves==(2,4) else "-"


def act(reserves,bit):
    e,m = reserves
    if bit and e in (5,6) and m<=2:
        return ("keep","send")
    if e in (3,5) or e==4 and m<=2:
        return "send"
    return "keep"


def pulse(b,key,preset):
    if key=="-":
        return F(0),F(0)
    weights = observed((1,-1,-1,-1),INPUT[key],tickets(H,b,preset))
    return tuple(STATION*z for z in weights)


def binary(x):
    return ((False,1-x),(True,x))


def cycle(k,world,mode,preset):
    w,b,*_ = center(k)
    positive = pulse(b,"D",preset)
    tally = [F(0)]*6
    for z,r in transit(A,1).items():
        for bit,s in binary(positive[world]):
            stored = bit^(mode=="write")
            if mode=="match":
                wires = binary((1-w)*positive[0]+w*positive[1])
            elif mode=="within":
                wires = binary(positive[world])
            else:
                wires = ((stored^(mode=="wire"),F(1)),)
            for gate,t in wires:
                key = question(z,gate)
                tally[3+("-","D","M").index(key)] += r*s*t
                for state,h in transit(z,int(key!="-")).items():
                    for flip,u in binary(pulse(b,key,preset)[world]):
                        if not u:
                            continue
                        rule = act(state,stored^flip^(mode=="read"))
                        result = replay(state,1,H,False,rule)
                        mass = r*s*t*h*u
                        tally[0] += mass*result[world]
                        tally[1] += mass*result[2]
                        tally[2] += mass
    tally[2] = 1-tally[2]
    return tuple(tally)
