"""Score registered spherical exteriors on EHT VI table 2 with frozen columns."""
import csv
from fractions import Fraction as F
import io
import json
from pathlib import Path
import sys
import unittest

from gravity.compact_binary.strong_fall import records
from gravity.spherical_collapse.exchange import contacts,ordering,shadow
from gravity.spherical_collapse.exterior.interval import I
from simulator import evidence as simulator,parity
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
PREPS = ("ideal","stage-survival")
DENSITIES = (*range(1,13),16,24,32,64,128,256)
GRID = dict(part=[*PREPS,"tests",*map(str,DENSITIES)])
CASES = ("sgra-universal-clock-shadow","sgr-a-shadow-size")
PRIMARY = (("VLTI",-.08,-.17,.01),("Keck",-.04,-.14,.05))
SOURCES = {p.name:sha(p) for p in (Path(__file__),HERE/"test_shadow.py",HERE/"protocol.md",
           records.SGRA,records.HERE/"shadow_variants.csv",Path(contacts.__file__))}


def reports(preparation):
    return [simulator.evaluate(preparation,k)[0] for k in CASES]


def comparable(old,new):
    # The generic comparison omits credible-interval endpoints. Require them explicitly.
    for r,key in zip((old,new),CASES):
        if r["case"]!=key or parity.fingerprint(r)!=parity.baseline("ideal")[1][key]:
            return False
        pts = r["comparison"]["points"]
        if len(pts)!=2 or r["standard"]["status"]!="PASS":
            return False
        for p,(name,y,lo,hi) in zip(pts,PRIMARY):
            if (p["setting"],p["observed"],p["credible68_low"],p["credible68_high"],
                p["standard"],p["observed_se"])!=(name,y,lo,hi,0,None):
                return False
    return (old["standard"]["theory"]==new["standard"]["theory"] and
            old["comparison"]["unit"]==new["comparison"]["unit"] and
            old["source"].endswith("ac6756") and new["source"].endswith("ac6674"))


def compare(preparation):
    old,new = reports(preparation)
    if not comparable(old,new) or (old["status"],new["status"])!=("GAP","PASS"):
        raise ValueError("protocol or outcome")
    if any(parity.baseline(preparation)[1][r["case"]]!=parity.fingerprint(r) for r in (old,new)):
        raise ValueError("preparation")
    result = dict(primary=PRIMARY,source=[r["source"] for r in (old,new)],
                  generic_match=parity.same_measurement(old,new))
    variants = []
    with (records.HERE/"shadow_variants.csv").open() as stream:
        for v in csv.DictReader(stream):
            c = F(v["mean"])
            variants.append((c-F(v["minus68"]),c+F(v["plus68"])))
    limits = [(F(str(lo)),F(str(hi))) for _,_,lo,hi in PRIMARY]+variants
    prepared,history = ordering.prepare(contacts.GROUPED)
    initial = prepared
    for moves in reversed(history):
        initial = ordering.undo(initial,moves)
    if initial!=contacts.GROUPED or contacts.edge_histogram(prepared)!=(0,1,0):
        raise ValueError("ring or inverse")
    for tag,d in (("universal",records.shadow_excess(None)),("one",records.shadow_excess(1)),
                  ("alternating",shadow.critical_curve(prepared)[-1]),
                  ("grouped",shadow.critical_curve(contacts.GROUPED)[-1]),("standard",I(0))):
        inside = [lo<=d.low and d.high<=hi for lo,hi in limits]
        if len(inside)!=24:
            raise ValueError("EHT VI sensitivity coverage")
        def ends(v):
            return [float(v.low),float(v.high)]
        result[tag] = dict(prediction=ends(d),inside=inside[:2],all_calibrations=sum(inside),
                           individual=inside,signed=[ends(d-F(str(y))) for _,y,_,_ in PRIMARY])
    for key,r in (("universal",old),("alternating",new)):
        x,y = result[key]["prediction"]
        if not all(x-1e-14<=p["hajduch"]<=y+1e-14 for p in r["comparison"]["points"]):
            raise ValueError("registered prediction changed")
    return result


def squared(x):
    """Squared ratio to Schwarzschild for the alternating exterior, x = R/Rs."""
    if x<=1:
        raise ValueError("exterior shells only")
    return 4*x**3/(27*(x-1))


def sample(n,offset):
    k = (3*n//2 if not offset else (F(3*n,2)-offset)//1)
    return min(squared(F(j,n)+offset/n) for j in (k,k+1) if j+offset>n)


def bracket(n):
    # The lower of two adjacent samples peaks where the decreasing and
    # increasing arms meet. x=1 is only a limiting endpoint.
    h = F(1,n)
    lo,hi = max(F(1),F(3,2)-h),F(3,2)
    for _ in range(84):
        x = (lo+hi)/2
        if squared(x)>squared(x+h):
            lo = x
        else:
            hi = x
    return squared(lo+h),squared(hi+h)


def radial(n):
    low,high = bracket(n)
    # Independent sweep by shell index, including both offsets of the half step.
    direct = []
    for k in range(1024):
        offset = F(k,1024)
        q = min(squared(F(j,n)+offset/n) for j in range(n,2*n+2) if j+offset>n)
        if q!=sample(n,offset) or q>high or q<1:
            raise ArithmeticError("shell minimum")
        direct.append(q)
    if any(low<=(1+F(str(v)))**2<high for _,_,_,v in PRIMARY):
        raise ArithmeticError("unresolved threshold")
    z = I(low,high).sqrt()-1
    return dict(n=n,bracket=[str(low),str(high)],worst=[float(z.low),float(z.high)],
                aligned=str(direct[0]),sample_max_squared=str(max(direct)),
                all_offsets=[high<=(1+F(str(v)))**2 for _,_,_,v in PRIMARY])


def trial(part):
    if part in PREPS:
        return compare(part)
    if part=="tests":
        log = io.StringIO()
        suite = unittest.defaultTestLoader.loadTestsFromName("synthesis.relativity.individual.test_shadow")
        run = unittest.TextTestRunner(stream=log).run(suite)
        if not run.wasSuccessful():
            raise ArithmeticError(log.getvalue())
        return dict(tests=run.testsRun)
    return radial(int(part))


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=trial(part)))
        verdict("diagnostic")
    else:
        packets,ids = collect("individual-shadow-run",GRID,lambda r:r["sources"]==SOURCES)
        rows = {k:packets[k,]["row"] for k in GRID["part"]}
        grid = [rows[str(n)] for n in DENSITIES]
        if rows["ideal"]!=rows["stage-survival"] or any(
                F(x["bracket"][0])<=F(y["bracket"][1]) for x,y in zip(grid,grid[1:])):
            raise ArithmeticError("preparations or monotonicity")
        first = [next(r["n"] for r in grid if r["all_offsets"][i]) for i in range(2)]
        base = rows["ideal"]
        ok = base["universal"]["inside"]==[False,True] and all(base["alternating"]["inside"])
        evidence("summary",dict(sources=SOURCES,inputs=ids,original=base,preparations=PREPS,
                 tests=rows["tests"],both_pass=ok,first_guaranteed=first,grids=grid))
        verdict("pass" if ok else "gap")
