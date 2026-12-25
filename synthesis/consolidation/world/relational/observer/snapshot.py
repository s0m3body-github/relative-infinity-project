"""One fixed instrument, an unknown instrument, and an instrument with a survey."""
from contextlib import redirect_stdout
from fractions import Fraction as F
from functools import lru_cache
from io import StringIO
from itertools import combinations
from pathlib import Path
import runpy

from . import referee
from .calibration import check as m
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = referee.FILES + [HERE/i for i in ("snapshot-protocol.md","snapshot-push.json",
    "snapshot_supplied.py","test_snapshot.py","referee.py","observer-referee.json")]
W,G,E,_ = m.grid(1024)
Z = m.Z
PPM = F(1,10**6)
RHO = 5*PPM
MAG = {172:50,173:48,174:45,177:45,178:49}
SAMPLES = W[172]+E,W[173],W[174]-E
TIMES = (10,12,14,20)
PARTS = ["tests","supplied","survey","history","words"] + [
    f"block-{j}" for j in range(44)]+[f"pair-{i}" for i in MAG]+[
    f"prior-{p}" for p in referee.PARTS if p!="tests"]
read = lru_cache(None)(m.observe)


def actual(k):
    return G[k-1]+{173:-RHO,174:RHO}.get(k,0)


def words(r):
    result = []
    for n in (1262,1280):
        d = abs((20*n*W[r]+176)%360-180)
        assert not F(1041070,100000)<=d<=F(1041078,100000)
        result.append(int(d<F(1041070,100000)))
    return result


def distance(x,y):
    return max(x[1]-y[0],y[1]-x[0])


def gap(i,k,l,r,t):
    # Rank i vs rank i+k, with the two settings independently in [l,r].
    # Monotonicity in m. Pad for speed and scaled time at fixed m.
    width = m.speed(r)[1]-m.speed(l)[0]
    return read(r,W[i+k]-E,t)[0]-read(l,W[i]+E,t)[1]-2*(1+t)*width


def merged(k,t):
    g = actual(k)
    cases = [read(g,s,t) for s in SAMPLES]
    assert all(v[2] for v in cases)
    return [int(s>g) for s in SAMPLES]


def block(j):
    cells = []
    for i in range(j,352,44):
        g = G[i]
        h = actual(i+1)
        fixed = [gap(i,1,h,h,t) for t in (10,12)]
        known = [min(gap(i,1,g+RHO*F(u,8),g+RHO*F(u+1,8),t)
                     for u in range(-8,8)) for t in (10,12)]
        residue = []
        for t in TIMES:
            k = 2 if t<14 else 3
            if i+k>=353:
                residue.append(None)
            else:
                residue.append(max(gap(i,k,x-RHO,x+RHO,t) for x in G[i:i+k]))
        ranges = [(-5,F(5,2)),(-F(5,2),5)] if i+1 in MAG else [(-5,5)]
        tag = min(gap(i,1,g+l*PPM,g+r*PPM,12) for l,r in ranges)
        late = merged(i+1,14)
        cells.append(dict(station=i+1,fixed=fixed,known=known,residue=residue,tag=tag,late=late))
    return dict(cells=cells,flags=[c["station"] for c in cells if len(set(c["late"]))!=1])


def pair(station):
    # Every pair assigned here differs first at this station.
    off = lambda k,b: G[k-1]+MAG[k]*PPM*(1 if b else -1)/10
    i = station-1
    a,b = W[i]+E,W[i+1]-E
    common = max(distance(read(g,a,12),read(g,b,12)) for k,g in enumerate(G,1) if k not in MAG)
    rows = []
    for u,v in combinations(range(32),2):
        j = next(z for z in range(5) if ((u^v)>>z)&1)
        if list(MAG)[j]!=station:
            continue
        if (u>>j)&1:
            u,v = v,u
        spread = max(common,max(distance(read(off(k,(u>>z)&1),a,12),
                                          read(off(k,(v>>z)&1),b,12)) for z,k in enumerate(MAG)))
        rows.append((u,v,spread))
    worst = max(v for _,_,v in rows)
    return dict(edges=rows,worst=worst,flags=[] if worst<Z//5 else [station])


def survey():
    return max(distance(read(g-(RHO if k==174 else 0),W[173]+E,12),
                        read(g+(3*PPM if k==174 else 0),W[174]-E,12))
               for k,g in enumerate(G,1))


def history():
    mid = G[173]
    base = m.speed(mid)
    scale = max(abs(x-Z) for s in (mid-E,mid+E) for x in m.div(m.speed(s),base))
    assert scale*10**8<423*Z
    checks = []
    for k,g in enumerate(G,1):
        a,b = m.speed(g-RHO)[1],m.speed(g+RHO)[0]
        lo,hi = m.speed(g)
        assert a*Z < lo*(Z-scale) and hi*(Z+scale) < b*Z
        if g!=mid:
            checks.append(read(g,mid,20)[2])
    return dict(scale_error=scale,exits=sum(checks),flags=[] if all(checks) else ["exit"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_snapshot")
    if part=="supplied":
        stream = StringIO()
        with redirect_stdout(stream):
            runpy.run_path(str(HERE/"snapshot_supplied.py"),run_name="__main__")
        return dict(log=stream.getvalue(),flags=[] if "PASS." in stream.getvalue() else ["replay"])
    if part=="history":
        return history()
    if part=="survey":
        d = survey()
        return dict(width=d,flags=[] if d<Z//5 else ["survey"])
    if part=="words":
        return dict(words=[words(i) for i in range(172,175)],
                    traces={t:[[read(actual(k),s,t) for k in (173,174)] for s in SAMPLES]
                            for t in TIMES},flags=[])
    if part.startswith("prior-"):
        return referee.evaluate(part[6:])
    name,num = part.split("-")
    return (block if name=="block" else pair)(int(num))


def review(rows):
    a = [c for i in range(44) for c in rows[f"block-{i}"]["cells"]]
    edges = [e for k in MAG for e in rows[f"pair-{k}"]["edges"]]
    audit = referee.review({p[6:]:v for p,v in rows.items() if p.startswith("prior-")})
    def mins(key,n):
        return [min(c[key][j] for c in a if c[key][j] is not None) for j in range(n)]
    fixed,known,residue = mins("fixed",2),mins("known",2),mins("residue",4)
    tag = min(c["tag"] for c in a)
    worst = max(d for u,v,d in edges)
    jitter = tag-112*Z//100000
    checks = [sorted(c["station"] for c in a)==list(range(1,353)),
              min(fixed+known+residue+[jitter])>Z//5,
              {tuple(sorted((u,v))) for u,v,_ in edges}==set(combinations(range(32),2)),
              worst<Z//5,not audit["flags"],rows["history"]["exits"]==351]
    return dict(scale=Z,fixed=fixed,known=known,residue=residue,sign=tag,jitter=jitter,
                edges=len(edges),max_clique_width=worst,replay=audit,
                flags=[j for j,c in enumerate(checks) if not c])


if __name__=="__main__":
    run("observer-snapshot",PARTS,FILES,evaluate,review)
