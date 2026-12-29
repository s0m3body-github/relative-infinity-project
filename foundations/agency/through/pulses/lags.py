"""Finite hidden programs and a one-bit comparison at a positive delay."""
from collections import defaultdict
from fractions import Fraction as F
from ..tag import TYPES


def marked(i,command):
    """The comparison terminal receives the challenge tags after action."""
    launch, switch = divmod(command,2)
    return TYPES[i][command] * (-1)**(launch ^ switch)


def move(permutation,stay,bias=None):
    """Mix the identity, one permutation and an optional fixed destination."""
    return [[stay*(i==j)+(permutation[i]==j)+(j==bias) for j in range(6)] for i in range(6)]


def lost(has_path):
    """One persistent record and one instantly renewed population."""
    k = 4 if has_path else 2
    table = move(tuple(range(6)),1)
    table[k] = table[k+1] = [int(j//2==k//2) for j in range(6)]
    start = [1,1,0,0,0,0]
    start[k] = start[k+1] = 1
    return table, start


def history_law(p,start,commands):
    states = {(i,()):F(w,sum(start)) for i,w in enumerate(start) if w}
    for cmd in commands:
        nxt = defaultdict(F)
        for (i,past),mass in states.items():
            reply = past+(TYPES[i][cmd],)
            for k,w in enumerate(p[i]):
                if w:
                    nxt[k,reply] += mass*F(w,sum(p[i]))
        states = nxt
    law = defaultdict(F)
    for (_,record),mass in states.items():
        law[record] += mass
    return law


def moments(p,start,retention,length=12):
    """Independent route using the sign coefficient of a transmitting program."""
    if len(set(map(sum,p)))!=1:
        raise ValueError("use a common denominator")
    t = (0,0,0,0,1,-1)
    v = t
    rowden = sum(p[0])
    out = []
    for k in range(1,length+1):
        v = tuple(sum(i*j for i,j in zip(row,v)) for row in p)
        out.append(F(sum(start[i]*t[i]*v[i] for i in range(6)),sum(start)*rowden**k)
                   *retention**k)
    return out


def wire(p,start,retention,length=12):
    """Enumerate local terminal states, including the actual noisy stored mark.

    Each time step between contacts changes the type and may flip the mark.
    A matching last mark routes a pulse to the positive output.
    """
    state = defaultdict(F)
    for i,w in enumerate(start):
        if w:
            for cmd in range(4):
                state[i,marked(i,cmd)] += F(w,4*sum(start))
    out = []
    for _ in range(length):
        arrived = defaultdict(F)
        for (i,m),mass in state.items():
            for j,w in enumerate(p[i]):
                if w:
                    v = mass*F(w,sum(p[i]))
                    arrived[j,m] += v*(1+retention)/2
                    arrived[j,-m] += v*(1-retention)/2
        plus = sum(v*F(sum(marked(i,cmd)==m for cmd in range(4)),4)
                   for (i,m),v in arrived.items())
        if sum(arrived.values())!=1:
            raise ArithmeticError("lost histories")
        out.append(2*plus-1)
        state = arrived
    return out


def linear(a,b):
    rows = [list(map(F,row))+[F(x)] for row,x in zip(a,b,strict=True)]
    for k in range(len(rows)):
        pivot = next((i for i in range(k,len(rows)) if rows[i][k]),None)
        if pivot is None:
            return None
        rows[pivot],rows[k] = rows[k],rows[pivot]
        lead = rows[k][k]
        rows[k] = [x/lead for x in rows[k]]
        for i,row in enumerate(rows):
            if i!=k and row[k]:
                rows[i] = [x-row[k]*y for x,y in zip(row,rows[k])]
    return [row[-1] for row in rows]


def solve(data,dim=6):
    """Input is positive-delay averages only. Assumes invertibility as stated."""
    if len(data)<2*dim:
        raise ValueError("insufficient delays")
    for d in range(dim,0,-1):
        # Rows and columns start at 1. data[0] is the first delay.
        coeff = linear([data[k+1:k+1+d] for k in range(d)],data[:d])
        if coeff is None:
            continue
        if not all(sum(x*y for x,y in zip(coeff,data[k:k+d]))==data[k-1]
                   for k in range(1,len(data)-d+1)):
            raise ValueError("failed later-delay check")
        return sum(x*y for x,y in zip(coeff,data[:d])), d
    if any(data):
        raise ValueError("no invertible extension")
    return F(0),0
