"""Count states of a deterministic external predictor. No access by physical bodies."""
from math import acos, cos, sin, sqrt, pi
from pathlib import Path
from scipy.special import ellipk
from simulator import observer_register as law
from ..reflector.batch import run, tests
from . import isolation_bounds as flight

HERE = Path(__file__).parent
FILES = [HERE/f for f in ("writer-protocol.md","writer-push.json","test_writer.py",
                           "isolation_bounds.py","alignment.py")]+["simulator/observer_register.py"]
DEN = (0,1,2,4,5,8,16)
PARTS = ["tests","alias"]+[f"unit-{q}" for q in DEN]+[f"irr-{i}" for i in range(64)]


def minimal(word):
    """First possible repeated state = length minus longest repeated suffix."""
    if not word:
        raise ValueError("the task includes stopping immediately")
    s = word[::-1]
    z = [0]*len(s)
    left = right = 0
    for i in range(1,len(s)):
        if i<right:
            z[i] = min(right-i,z[i-left])
        while i+z[i]<len(s) and s[z[i]]==s[i+z[i]]:
            z[i] += 1
        if i+z[i]>right:
            left,right = i,i+z[i]
    best = max(z)
    period = z.index(best) if best else 1
    count = len(s)-best
    start = count-period
    # A test at the bound includes all observations through the terminal prefix.
    state = 0
    for bit in word:
        if word[state]!=bit:
            raise ArithmeticError("invalid loop")
        state = state+1 if state+1<count else start
    return dict(states=count,bits=(count-1).bit_length(),entry=start,period=period,
                overlap=best,replay=True)


def enumerate_loops(word):
    for size in range(1,len(word)+1):
        for start in range(size):
            if word[size:]==word[start:start+len(word)-size]:
                return size
    raise AssertionError("finite word")


def suffixes(word):
    # For any i,j with offset d, suffix (pivot[d]-i) mod N separates them.
    n = len(word)
    pivot = [None]
    for d in range(1,n):
        pivot.append(next((i for i in range(n) if word[i]!=word[(i+d)%n]),None))
    missing = [d for d in range(1,n) if pivot[d] is None]
    pairs = longest = 0
    for j in range(1,n):
        for i in range(j):
            k = pivot[j-i]
            if k is None:
                continue
            t = (k-i)%n
            if word[(i+t)%n]==word[(j+t)%n]:
                raise ArithmeticError("common continuation failed")
            longest = max(longest,t)
            pairs += 1
    return dict(pivot=pivot,pairs=pairs,longest=longest,missing=missing)


def effective(q):
    gamma = pi/8 if q=="irr" else acos(1/q if q else 0.)/2
    return law.stokes(complex(cos(gamma)),complex(sin(gamma)))[0]


def calculation(n,w):
    d = flight.lag(n,w)
    return flight.overlap(d,1/3),d


def trace(lo,stop,w):
    angle = pi*w/9
    x,y = 1.,0.
    step = getattr(law.rotate,"py_func",law.rotate)
    # Start from the blank, including when a job handles a late block.
    for _ in range(lo):
        x,y = step(x,y,angle)
    bits = ""
    worst = [0.]*3
    closest = (1.,None,None)
    flags = []
    for n in range(lo,stop):
        action,d = calculation(n,w)
        m = pi/4*(cos(pi/45)*x+sin(pi/45)*y)
        distance = float(2*ellipk(m)/pi-1)
        a,b = (flight.ordered(distance,1/3,k)[0] for k in (512,1024))
        ordered = 2*((4*b-a)/3)**2
        diff = [abs(complex(x,y)-complex(cos(n*angle),sin(n*angle))),
                abs(d-distance),abs(ordered-action)]
        worst = list(map(max,worst,diff))
        if max(diff)>=1.e-8 or (action>1/24)!=(ordered>1/24) or abs(action-1/24)<1.e-10:
            flags.append([n,action,ordered,diff])
        bits += str(int(action>1/24))
        closest = min(closest,(abs(action-1/24),n,action))
        x,y = step(x,y,angle)
    return dict(first=lo,word=bits,max_errors=worst,closest=closest,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_writer",__package__+".test_finite_reader")
    if part=="alias":
        trials = [dict(w=w,angle=108*w*pi/9,action=val,d=d,speed=(1/3 if val>1/24 else 0.))
                  for w in (1,107/108) for val,d in [calculation(108,w)]]
        return dict(trials=trials,flags=[] if [z["speed"] for z in trials]==[1/3,0.] else ["alias"])
    kind,q = part.split("-")
    q = int(q)
    if kind=="irr":
        return trace(q*128,(q+1)*128+int(q==63),effective(kind))
    n = 18*q if q else 1
    z = trace(0,2*n,effective(q))
    word = z["word"][:n]
    z.update(suffixes(word),**minimal(z["word"]))
    if z["word"]!=word*2 or z["missing"] or z["states"]!=n:
        z["flags"].append("period")
    if word[0]!="1" or (q and word[n//2]+word[n//3]!="00"):
        z["flags"].append("anchors")
    return z


def review(rows):
    irr = [rows[f"irr-{i}"] for i in range(64)]
    word = "".join(z["word"] for z in irr)
    table = {}
    flags = []
    for k in range(4,14):
        h = 2**k
        z = minimal(word[:h+1])
        if h<=512:
            z["direct"] = enumerate_loops(word[:h+1])
            if z["states"]!=z["direct"]:
                flags.append(h)
        table[str(h)] = z
    periods = {str(q):{k:rows[f"unit-{q}"][k] for k in ("pairs","states","bits","closest")}
               for q in DEN}
    return dict(horizons=table,periods=periods,closest=min(z["closest"] for z in irr),
                max_errors=list(map(max,zip(*(r["max_errors"] for r in rows.values() if "word" in r)))),
                flags=flags)


if __name__=="__main__":
    run("observer-writer",PARTS,FILES,evaluate,review)
