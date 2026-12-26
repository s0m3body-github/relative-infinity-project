"""Five phases, one position measurement. The certificate replay uses no SDP solver."""
from itertools import combinations
import json
from flint import acb, arb
from . import certificate as c
from .counting import PATTERNS as F
from .transfer import target

SCALE = 10**17
I = range(5)
PAIRS = list(combinations(I,2))


def gram(n):
    if type(n) is not int or n<1:
        raise ValueError("Particle number")
    return [[((2+acb(0,arb.pi()*(j-i)/32).exp())/3)**n for j in I] for i in I]


def targets(mode):
    grids = {"60":(60,), "90":(90,), "both":(60,90)}[mode]
    return [[arb(t) for i in I for t in target(m,26+i)] for m in grids]


def labels(mode):
    tables = targets(mode)
    for y in tables:
        for i,j in PAIRS:
            if (i,j)==(3,4):
                continue
            if not any(abs(y[4*i+k]-y[4*j+k])>arb(".02") for k in range(4)):
                raise ArithmeticError("Missing incompatible pair")
    for group in ((0,), (1,), (2,), (3,4)):
        for k in range(4):
            entries = [y[4*i+k] for y in tables for i in group]
            if not all(abs(a-b)<arb(".02") for a,b in combinations(entries,2)):
                raise ArithmeticError("Diameter exceeds label tolerance")
    return 4


def unpack(v,unit=SCALE):
    if len(v)!=25 or not all(type(q) is int for q in v):
        raise ValueError("Hermitian input")
    a = [[acb(v[i] if i==j else 0)/unit for j in I] for i in I]
    for k,(i,j) in enumerate(PAIRS):
        a[i][j] = acb(v[5+2*k],v[6+2*k])/unit
        a[j][i] = a[i][j].conjugate()
    return a


def pack(a,unit=SCALE):
    return [round(float(z)*unit) for z in [a[i][i].real for i in I]+
            [x for i,j in PAIRS for x in (a[i][j].real,a[i][j].imag)]]


def upper(n,r,mode,raw):
    if r not in (1,2) or len(raw)!=5:
        raise ValueError("Wrong number of outcomes")
    g = gram(n)
    blocks = list(map(unpack,raw))
    other = [[g[i][j]-sum(a[i][j] for a in blocks) for j in I] for i in I]
    for a in blocks+[other]:
        c.pivots(a)
    out = [sum(a[i][i].real*f[j] for a,f in zip(blocks,F))/r for i in I for j in range(4)]
    errors = [abs(p-t) for y in targets(mode) for p,t in zip(out,y,strict=True)]
    if not all(e<arb(".01") for e in errors):
        raise ArithmeticError("Position error")
    return max(map(float,errors))


def lower(n,r,mode,d,h):
    if r not in (1,2) or len(d)!=20 or any(type(u) is not int for u in d):
        raise ValueError("Functional")
    g = gram(n)
    a = unpack(h)
    c.pivots(a)
    for f in F:
        b = [row.copy() for row in a]
        for i in I:
            b[i][i] -= arb(sum(x*y for x,y in zip(f,d[4*i:4*i+4])))/(r*SCALE)
        c.pivots(b)
    score = sum(a[i][j]*g[j][i] for i in I for j in I)
    # Choose the most restrictive target at each signed coordinate.
    goal = sum(max((t*z).lower() for t in col)
               for z,col in zip(d,zip(*targets(mode)),strict=True))/SCALE
    norm = arb(sum(map(abs,d)))/SCALE
    if not score.imag.contains(0) or not goal-score.real>arb(".01")*norm or not norm>0:
        raise ArithmeticError("Insufficient separation")
    return float((goal-score.real)/norm)


def check(name,row):
    mode,side = name.split("-")
    n,r = row["n"],int(side)
    if row["flags"] or labels(mode)!=4:
        raise ValueError("Incomplete outcome")
    return [n,upper(n,r,mode,row["raw"]),lower(n-1,r,mode,row["d"],row["h"])]


def archive():
    return json.loads((c.HERE/"five.json").read_text())["results"]


def verify():
    data = archive()
    keys = [m+"-"+s for m in ("60","90","both") for s in ("1","2")]
    if set(keys)!=set(data):
        raise ValueError("Five-phase table coverage")
    return {k:check(k,data[k]) for k in keys}


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
