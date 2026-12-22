"""Enclose the positive-height spectral root and the sign of its derivative.

Use this file in review/ alongside ../verify.py. Python 3.10+, standard library.
Default regenerates the fixed-point transfers. Pass --quick to trust the nodes.
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
import importlib.util
import json
from math import cos, pi
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("spectral", HERE.parent / "verify.py")
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)
S, K, require = v.S, v.K, v.require
# Coordinates in 10^-15 units. w is scaled by the physical radius R.
L, U, R = 10**15, 10**12, Q(".016")
PANELS = 64
ERROR = {512: Q(".000085"), 1024: Q(".000030"),
         2048: Q(".000016"), 4096: Q(".000013")}
MODES = 6


def directions():
    # Enclose the octant directions by nested integer square roots and rotate.
    lo, hi = v.root(Q(2))
    directions = []
    for lower, upper in [(Q(1), Q(1)), (v.root(2+lo)[0]/2, v.root(2+hi)[1]/2),
                         (lo/2, hi/2), (v.root(2-hi)[0]/2, v.root(2-lo)[1]/2),
                         (Q(0), Q(0))]:
        n = lower*U//1
        require(0 <= upper*U-n < 2, "direction")
        directions.append(n)
    out = list(zip(directions[:4], directions[::-1][:4]))
    for j in range(3):
        out.extend([(-y, x) for x, y in out[-4:]])
    return out


UNIT = directions()


def interval(i):
    if i < PANELS:
        return tuple(Q("-.981")+Q(".15")*j/PANELS for j in (i, i+1))
    # Additional very narrow panels at the two true phase endpoints.
    lo, hi = v.root(Q(2))
    x, y = (2-hi, 2-lo) if i == PANELS else (2+lo, 2+hi)
    return -v.root((2+v.root(y)[1])/4)[1], -v.root((2+v.root(x)[0])/4)[0]


def tasks():
    return [(n, i) for i in range(PANELS+2)
            for n in ((512, 2048) if i < PANELS else (1024, 4096))]


@lru_cache(maxsize=1)
def proposals():
    return json.loads((HERE / "data/branch.json").read_text())["rows"]


def propose(i):
    # Floats only choose a centre. Every stored centre is checked independently.
    y = float(sum(interval(i))/2)
    row = min(proposals(), key=lambda r: abs(cos(r["j"]*pi/16)-y))
    return [round(row[k]*10**9)*10**6 for k in ("a", "h")]


@lru_cache(maxsize=4)
def bumps(n):
    top = (8*n)**2
    def at(j):
        bottom = top-j*j
        if 50*bottom < top:
            return 0
        return K*v.exponential(((-S*top)//bottom, 0), 6)[0]//S
    return [at(i) for i in range(8*n-1, 0, -2)]


def coefficients(n, a, h):
    # Same second-order polynomial and normalization as ../verify.py.
    add, prod, scale, one, zero = v.add, v.prod, v.scale, v.ONE, v.ZERO
    arg = scale((-h, a), S, 2*L)
    plus, minus = v.exponential(arg), v.exponential(scale(arg, -1, 1))
    c = scale(add(plus, minus), 1, 2)
    r = scale((plus[1]-minus[1], minus[0]-plus[0]), 1, 2)
    diagonal = prod(scale(r, -2, 1), c)
    off = c[1], -c[0]
    u = scale(diagonal, 1, n)
    p = add(u, scale(prod(u, u), 1, 2))
    t = add(one, scale(u, 1, 2))

    def packet(ratio):
        l, m, b, d = one, zero, zero, one
        for f in bumps(n):
            g = scale(off, f, n*S*ratio)
            x, y = add(one, scale(prod(g, g), 1, 2)), prod(g, t)
            z = add(x, p)
            l, m = add(prod(x, l), prod(y, m)), add(prod(y, l), prod(z, m))
            b, d = add(prod(x, b), prod(y, d)), add(prod(y, b), prod(z, d))
        return add(prod(l,l),prod(m,m)), add(prod(l,b),prod(m,d)), add(prod(b,b),prod(d,d))

    x, y, z = packet(1)
    l, m, _ = packet(2)
    g = v.exponential(scale(diagonal, 4, 1), 5)
    y, z = prod(g, y), prod(g, prod(g, z))
    return [list(add(prod(prod(l, l), x), prod(prod(m, m), z))),
            list(prod(l, scale(prod(m, y), 2, 1)))]


def nodes(n, i, centre=None):
    a, h = propose(i) if centre is None else centre
    return dict(n=n, i=i, centre=[a, h],
                values=[coefficients(n, a+16*x, h+16*y) for x, y in UNIT])


def scalar_checks():
    v.normalization()
    v.bounds()
    require(L == 1000*U and 16*U == R*L and S % (2*L) == 0, "coordinates")
    for n, cap in ERROR.items():
        local = Q(1,2*n*n)+Q("3e-7")
        require(v.exp(Q(".128"))*(v.exp(32*local)-1)+Q("1e-10") < cap, "step budget")
        require(Q("1e-13")*n+Q("1.002")*(1+Q(1,n))*Q("2e-7")/Q("2.718")
                < Q("3e-7"), "roundoff")
    require(v.exp(Q(".224")) < 2, "outer Cauchy bound")
    require(2*Q(1,4**16-1)+Q("1e-9") < Q("1e-8"), "DFT slack")
    for i in (PANELS, PANELS+1):
        a, b = interval(i)
        require(interval(0)[0] <= a < b <= interval(PANELS-1)[1], "endpoint")


def transform(values, column, k):
    re = im = 0
    for j, pair in enumerate(values):
        x, y = UNIT[(-j*k) % 16]
        a, h = pair[column]
        re += a*x-h*y
        im += a*y+h*x
    return Q(re,16*S*U), Q(im,16*S*U)


def norm(z, upper=True):
    return v.root(z[0]**2+z[1]**2)[int(upper)]


def disc(row):
    n, i = row["n"], row["i"]
    a, h = row["centre"]
    require(all(type(j) is int for j in (n,i,a,h)), "integer input")
    require(239*L <= 1000*a <= 250*L and 64*L <= 1000*h <= 84*L, "centre")
    samples = row["values"]
    require(len(samples) == 16 and all(len(pair) == 2 and
            all(len(z) == 2 and all(type(j) is int for j in z) for z in pair)
            for pair in samples), "samples")
    lo, hi = interval(i)
    y, width = (lo+hi)/2, (hi-lo)/2
    e = ERROR[n]+Q("1e-8")
    A, B = [[transform(samples, col, k) for k in range(MODES)] for col in (0,1)]
    F = [(r+y*t, u+y*w) for (r,u),(t,w) in zip(A,B)]
    b = [norm(z) for z in B]
    f = [norm(z) for z in F]
    error = [e+width*z for z in b]
    # At any real y in the panel the DFT error applies directly to A+y*B.
    # B itself is the half-difference of the results at y=1 and y=-1.
    for step in range(1, 101):
        s = Q(step, 1000)
        tail = 2*(s/4)**MODES/(1-s/4)
        deriv_tail = tail*(MODES/s+1/(4-s))
        rest = f[0]+error[0]+s*error[1]+tail+sum(
            (f[k]+error[k])*s**k for k in range(2, MODES))
        margin = s*norm(F[1], False)-rest
        if margin <= 0:
            continue
        rf = error[1]+deriv_tail+sum(
            k*(f[k]+error[k])*s**(k-1) for k in range(2, MODES))
        rb = e+tail+sum((b[k]+e)*s**k for k in range(1, MODES))
        uncertainty = b[0]*rf+f[1]*rb+rf*rb
        x, t = B[0]
        u, w = F[1]
        height = t*u-x*w-uncertainty
        angle = x*u+t*w-uncertainty
        # Round all recorded positive lower bounds down. Radii are exact.
        return dict(n=n, i=i, radius=step*16000000000, a=a, h=h,
                    margin=margin*L//1, height=height*L//1, angle=angle*L//1,
                    slope=(R*height/(f[1]+rf)**2)*L//1)
    return dict(n=n, i=i, radius=None, a=a, h=h, margin=0, height=0, angle=0, slope=0)


def audit(rows):
    scalar_checks()
    require([(r["n"],r["i"]) for r in rows] == tasks(), "complete ordered table")
    cells = [disc(r) for r in rows]
    meshes = {}
    for n in ERROR:
        block = [r for r in cells if r["n"]==n]
        meshes[n] = dict(count=len(block), max_radius=max(c["radius"] or 0 for c in block),
                         **{k:min(c[k] for c in block) for k in ("margin","height","angle","slope")})
    for i in range(0,len(cells),2):
        c, d = cells[i:i+2]
        if c["radius"] and d["radius"]:
            require((c["a"]-d["a"])**2+(c["h"]-d["h"])**2 <=
                    (c["radius"]+d["radius"])**2, "inconsistent mesh enclosures")
    return dict(meshes=meshes, scale=L, cells=cells,
                verified=all(c["margin"]>0 and c["height"]>0 and c["slope"]>0
                             for c in cells[1::2]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="trust the integer transfer table")
    args = parser.parse_args()
    rows = json.loads((HERE / "data/speed.json").read_text())
    if not args.quick:
        for row in rows:
            require(row == nodes(row["n"],row["i"],row["centre"]), "regenerated nodes")
    out = audit(rows)
    print(json.dumps(out["meshes"],indent=2))
    require(out["verified"], "speed derivative")
    print("Strict speed ordering verified. Lower bounds and radii use units of 10^-15.")


if __name__ == "__main__":
    main()
