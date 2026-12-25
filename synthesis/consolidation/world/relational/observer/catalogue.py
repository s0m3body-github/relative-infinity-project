"""A fixed launch arc. The digital machines are external to the physical solver."""
from fractions import Fraction as F
import json
from math import gcd
from pathlib import Path
from simulator.predictive_states import compile_stops
from ..reflector.batch import run, tests
from . import writer, writer_bounds as cert

HERE = Path(__file__).parent
FILES = writer.FILES+[HERE/v for v in ("writer.py","test_catalogue.py","cost-protocol.md",
    "cost-push.json","observer-writer-window.json","writer_bounds.py","isolation_margin.py",
    "reliability.py")]+["simulator/predictive_states.py","simulator/test_predictive_states.py"]
W = json.loads((HERE/"observer-writer-window.json").read_bytes())
LOW,HIGH = W["results"]["angle"]["bracket"]
U = cert.U
CODES = W["audit"]["calibration"]["108"]
PREDICTIONS = {128:(5,486),216:(15,2269),256:(22,3926),512:(87,29743),1024:(353,241169)}
PARTS = ["tests","report"]+[f"count-{q}" for q in PREDICTIONS]+[f"cuts-{i}" for i in range(48)]
REPORT = F(99698052,10**8)
GAINS = tuple(REPORT+F(offset,10**6) for offset in (-52,-50,0,50,52))


def slopes(Q):
    for q in range(1,Q+1):
        for p in range((99*q+1799)//1800,101*q//1800+1):
            if gcd(p,q)==1:
                yield F(p,q)


def bit(p,q,n):
    t = abs((360*n*p+176*q)%(360*q)-180*q)
    if t*U<q*LOW:
        return "1"
    if t*U>q*HIGH:
        return "0"
    # Report any undecided sign instead of assigning the midpoint's outcome.
    lo,hi = cert.position(t*U//q,cert.up(t*U,q))
    for k in (32768,131072):
        label = cert.bit(*cert.action(lo,hi,k))
        if label!="?":
            return label
    return "?"


def table(Q):
    # Enumerate independently by reducing all admissible (including redundant) ratios.
    values = sorted({F(p,q) for q in range(1,Q+1) for p in range(1,q//16+1)
                     if 99*q<=1800*p<=101*q})
    if values!=sorted(slopes(Q)):
        raise ArithmeticError("catalogue enumeration")
    H = 3*Q
    width = 2*Q
    mask = (1<<width)-1
    keys = set()
    words,cycles = [],[]
    flags = []
    for r in values:
        p,q = r.numerator,r.denominator
        word = "".join(bit(p,q,n) for n in range(H+1))
        if "?" in word:
            return dict(flags=[["unresolved",p,q]])
        words.append(word)
        # Discover the required loop from the finite stop string.
        machine = writer.minimal(word)
        size = machine["states"]
        key = int(word[:width],2)
        for t in range(size):
            keys.add(key)
            key = ((key<<1)&mask) | int(word[width+t])
        first = word[:size]
        starts = sum(a=="0" and b=="1" for a,b in zip(first[-1]+first[:-1],first))
        if machine["entry"] or size!=q or starts!=p or any(
                word[i]!=first[i%size] for i in range(H+1)):
            flags.append([p,q,size,starts])
        cycles.append([p,q,size,starts])
    explicit = None
    if Q<=256:
        t = compile_stops(words)
        explicit = len(t.output)
        if explicit!=len(keys) or any(t.sequence(i,H+1)!=w for i,w in zip(t.starts,words)):
            flags.append("original compiler")
    upper = sum(v[2] for v in cycles)
    if len(set(words))!=len(values) or len(keys)!=upper or (len(values),upper)!=PREDICTIONS[Q]:
        flags.append("prediction")
    d,a,b = min((18*(b-a),a,b) for a,b in zip(values,values[1:]))
    return dict(horizon=H,messages=len(set(words)),states=len(keys),upper=upper,
                state_bits=(len(keys)-1).bit_length(),message_bits=(len(values)-1).bit_length(),
                nearest=[str(a),str(b)],delta=str(d),ppm=float(d*10**6),cycles=cycles,
                explicit=explicit,flags=flags)


def check_slope(r):
    p,q = r.numerator,r.denominator
    # Compare both sides closest to the window edge in each orbit with the ODE.
    data = []
    for sign in ("0","1"):
        n = min((i for i in range(q) if bit(p,q,i)==sign),key=lambda i:
                abs(abs((360*i*p+176*q)%(360*q)-180*q)*2*U-(LOW+HIGH)*q))
        w = float(18*r)
        value,d = writer.calculation(n,w)
        data.append([n,sign,d,value])
    return dict(p=p,q=q,checks=data,flags=[n for n,s,d,z in data if (z>1/24)!=(s=="1")])


def band(ppm):
    lo,hi = REPORT-F(ppm,10**6),REPORT+F(ppm,10**6)
    start = end = 0
    cuts = []
    for a,b,n,sign in CODES["cuts"]:
        l,r = F(a),F(b)
        if l<=lo<=r or l<=hi<=r:
            raise ValueError("report endpoint undecided")
        start += r<lo
        end += r<hi
        if lo<l and r<hi:
            cuts.append(n)
    words = CODES["patterns"][start:end+1]
    count = len(set(words))
    return dict(cuts=cuts,indices=[start,end],count=count,bits=(count-1).bit_length(),
                decisions=[w[91]+w[108] for w in words])


def report():
    l1,h1,n1,s1 = CODES["cuts"][7]
    l2,h2,n2,s2 = CODES["cuts"][8]
    l1,h1,l2,h2 = map(F,(l1,h1,l2,h2))
    bounds = [(l2-h1)*500000,(h2-l1)*500000]
    radius = [10**6*min(REPORT-h1,l2-REPORT),10**6*min(REPORT-l1,h2-REPORT)]
    a,b = band(50),band(52)
    ok = ((n1,s1,n2,s2)==(91,1,108,-1) and a["decisions"]==["00"]
          and b["decisions"]==["10","00","01"]
          and F("51.5231")<bounds[0]<=bounds[1]<F("51.5637"))
    return dict(cut_ranges=[[float(l1),float(h1)],[float(l2),float(h2)]],
                half_gap_ppm=list(map(float,bounds)),report_radius_ppm=list(map(float,radius)),
                intervals=[a,b],flags=[] if ok else ["report"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_catalogue","simulator.test_predictive_states")
    if part=="report":
        return report()
    mode,i = part.split("-")
    if mode=="count":
        return table(int(i))
    cases = [check_slope(r) for r in list(slopes(1024))[int(i)::48]]
    return dict(cases=cases,flags=[r for r in cases if r["flags"]])


def review(rows):
    checks = [r for t in rows.values() for r in t.get("cases",())]
    covered = sorted(F(r["p"],r["q"]) for r in checks)==sorted(slopes(1024))
    return dict(table={q:{k:v for k,v in rows[f"count-{q}"].items() if k!="cycles"} for q in PREDICTIONS},
                pairs=len(checks),closest=min(abs(v[3]-1/24) for z in checks for v in z["checks"]),
                flags=[] if covered else ["coverage"])


if __name__=="__main__":
    run("observer-catalogue",PARTS,FILES,evaluate,review)
