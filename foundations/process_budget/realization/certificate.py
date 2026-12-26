"""Check a normalized position measurement with python-flint, independently of the search."""
import csv
from math import ceil
from pathlib import Path
from flint import acb, arb, ctx

HERE = Path(__file__).parent
FILES = ("10","10b","20","20b","40","40b")
P = (13,14,15)
WINDOWS = (24,36,48,60)
ctx.prec = 192


def load(tag):
    with (HERE/"input"/f"hp{tag}.csv").open() as f:
        rows = list(csv.DictReader(f))
    if [int(a["phase_units_pi_over_16"]) for a in rows] != list(P):
        raise ValueError("Phase order")
    for row in rows:
        if (row["inverse_h"] != tag.rstrip("b") or int(row["order"]) != 1+tag.endswith("b")
                or any(abs(arb(row[q])-arb("2.4")) >= arb("1e-8") for q in ("Q0","Q600"))):
            raise ValueError("Grid or normalization")
    return [[row[f"X{x}"] for x in WINDOWS] for row in rows]


def witness(n):
    rows = (HERE/"input"/"hp_matrices.txt").read_text().splitlines()
    return {int(a[0]):list(map(int,a[1:])) for a in (line.split() for line in rows)}[n]


def cap(n, err=".01"):
    e = arb(err)
    gap = 2*((1-((1-4*e*e).log()/n).exp())*9/8).sqrt().asin()
    length = arb.pi()/8
    k = ceil(float(length/gap))
    if not ((k-1)*gap < length and length < k*gap):
        raise ArithmeticError("Unresolved ceiling")
    return k


def overlap(n, m=1):
    return ((5+4*(arb.pi()*m/16).cos())/9)**n


def lower(y, sides, err):
    # Coarsen by the disjoint interiors at 36 and 60, and pool everything else.
    # A and B here are the two *preparations*, not the witness matrices.
    b, slope = arb(1), arb(0)
    for k,w in [(1,arb(5)/9),(3,arb(15)/8)]:
        u, v = w-1, 1/w-1
        b += sides*(u*arb(y[0][k])+v*arb(y[1][k]))/2
        slope += sides*(abs(u)+abs(v))/2
    b += slope*arb(err)
    if not 0 < b < 1:
        raise ArithmeticError("Bound outside (0,1)")
    n = 1
    while overlap(n) > b*b:
        n += 1
    if not overlap(n) < b*b:
        raise ArithmeticError("Ambiguous last overlap")
    margin = (overlap(n-1).sqrt()-b)/slope
    return n, b, margin


def gram(n, orientation=1):
    return [[((2+acb(0,arb.pi()*(k-j)*orientation/16).exp())/3)**n
             for k in P] for j in P]


def block(raw, unit):
    if len(raw) != 9 or not all(type(v) is int for v in raw):
        raise ValueError("Expected 9 integers")
    x = [[acb(0) for _ in P] for _ in P]
    for i in range(3):
        x[i][i] = acb(raw[i])/unit
    for p,(i,j) in enumerate(((0,1),(0,2),(1,2))):
        x[i][j] = acb(raw[3+2*p],raw[4+2*p])/unit
        x[j][i] = x[i][j].conjugate()
    return x


def reverse(raw):
    return [-a if i%9 in (4,6,8) else a for i,a in enumerate(raw)]


def pivots(x):
    # Independent Hermitian elimination. Exact Hermiticity follows from the construction.
    a = [row.copy() for row in x]
    result = []
    for k in range(3):
        p = a[k][k]
        if not (p.imag.contains(0) and p.real > 0):
            raise ArithmeticError(f"Uncertified pivot {k}")
        result.append(float(p.real))
        for i in range(k+1,3):
            for j in range(k+1,3):
                a[i][j] -= a[i][k]*a[k][j]/p.real
    return result


def matrices(n,raw,unit,orientation=1):
    g = gram(n,orientation)
    a, b = block(raw[:9],unit), block(raw[9:],unit)
    r = [[g[i][j]-a[i][j]-b[i][j] for j in range(3)] for i in range(3)]
    return a,b,r


def positions(a,b,r,sides):
    if sides not in (1,2):
        raise ValueError("Expected one or two sides")
    atoms = [(0,r*(100-sides)/100)]
    for sign in (1,-1)[:sides]:
        atoms.extend([(18*sign,r/100),(42*sign,a/sides),
                      (54*sign,24*b/(25*sides)),(66*sign,b/(25*sides))])
    return atoms


def expected(atoms,sides):
    if not sum(p for x,p in atoms).contains(1) or not all(p >= 0 for x,p in atoms):
        raise ArithmeticError("Position law")
    readings = [[sum(p for x,p in atoms if abs(x-sign*w)<12)
                 for w in WINDOWS] for sign in (1,-1)[:sides]]
    if sides==2 and not all((u-v).contains(0) for u,v in zip(*readings)):
        raise ArithmeticError("Broken symmetry")
    return readings[0]


def check(n, sides, raw, unit, orientation=1):
    mats = matrices(n,raw,unit,orientation)
    checks = [pivots(a) for a in mats]
    readings = [expected(positions(*(x[k][k].real for x in mats),sides),sides) for k in range(3)]
    return checks, readings


def off_grid(n, sides, raw, unit, phase):
    # Solve G c = (<psi_j | new>) and count only the projection on the input span.
    g = gram(n)
    v = [((2+acb(0,arb.pi()*(arb(str(phase))-j)/16).exp())/3)**n for j in P]
    for k in range(3):
        scale = g[k][k]
        v[k] /= scale
        g[k] = [a/scale for a in g[k]]
        for j in range(3):
            if j != k:
                z = g[j][k]
                g[j] = [a-z*b for a,b in zip(g[j],g[k])]
                v[j] -= z*v[k]
    def probability(mat):
        p = sum(v[i].conjugate()*mat[i][j]*v[j] for i in range(3) for j in range(3))
        if not p.imag.contains(0):
            raise ArithmeticError("Complex probability")
        return p.real
    weights = [probability(a) for a in matrices(n,raw,unit)]
    missing = 1-sum(weights)
    atoms = positions(*weights,sides) + [(0,missing)]
    return dict(missing=float(missing),sites=list(map(float,expected(atoms,sides))))


def assess(y, sides, n, raw=None, unit=10**6):
    k,b,margin = lower(y,sides,".01")
    checks, pred = check(n,sides,witness(n) if raw is None else raw,unit)
    residual = [[q-arb(t) for q,t in zip(row,target)] for row,target in zip(pred,y)]
    errors = [abs(e) for row in residual for e in row]
    gap = min(max(abs(arb(a)-arb(b)) for a,b in zip(y[i],y[j]))
              for i,j in ((0,1),(0,2),(1,2)))
    passive = any(abs(arb(a)-arb(b)) > (1-overlap(1)).sqrt()+arb(".02")
                  for a,b in zip(y[0],y[1]))
    return dict(lower=k, bound=float(b), upper_candidate=n, pivots=checks,
                labels=3 if gap>arb(".02012") else None, passive_excluded=passive,
                signed=[list(map(float,row)) for row in residual],
                accepted=all(e < arb(".01") for e in errors),
                buffer=float(min(margin,arb(".01")-max(errors))) if k==n else None,
                robust=k==n and margin>arb(".00006") and all(e<arb(".00994") for e in errors),
                looser_lower=lower(y,sides,".015")[0])


def report(tag):
    y = load(tag)
    records, flags = {}, []
    for sides,n in ((1,16),(2,33)):
        rec = assess(y,sides,n)
        if tag.startswith("40") and not (rec["robust"] and rec["labels"]==3 and rec["passive_excluded"]):
            flags.append("original certificate")
        rec["intermediate"] = [off_grid(n,sides,witness(n),10**6,p) for p in (13.5,14.5)]
        records[str(sides)] = rec
    return dict(tables=records,flags=flags)


if __name__ == "__main__":
    import json
    print(json.dumps({tag: report(tag) for tag in FILES}, indent=2))
