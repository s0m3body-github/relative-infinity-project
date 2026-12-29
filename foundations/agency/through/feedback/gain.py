"""Open Figure 2 aggregate audit. Keep the two signs and timing conventions."""
from cmath import exp, pi
from math import log, sqrt, inf
from pathlib import Path
from statistics import mean, pstdev, stdev
from xml.etree import ElementTree


def observations():
    sheet = ElementTree.parse(Path(__file__).with_name("data.xml"))
    d = {cell.get("r"):float(cell.findtext("{*}v")) for cell in sheet.iterfind(".//{*}c")
         if cell.find("{*}v") is not None}
    rows = []
    for start,label in ((3,1),(14,4),(25,5)):
        if d["A"+str(start)]!=label:
            raise ValueError("table")
        for i in range(10):
            n = str(start+i)
            if (d["B"+n],d["C"+n])!=(200*(i//5),1+i%5):
                raise ValueError("delay and frequency")
            rows.append([d[c+n] for c in "DEFGHIJKLM"])
    return rows


def audit(rows):
    a,b,c = (sum(rows[j:j+10],[]) for j in (0,10,20))
    pairs = [(x,y,z) for i,(x,y,z) in enumerate(zip(a,b,c)) if i%10<8]
    dup = sum(x==z for x,y,z in pairs)
    out = sum(not abs(1-y)<=x<=1+y for x,y,z in pairs)
    err = lambda fn:max(abs(fn(r[:8])-r[9]) for r in rows)
    return dict(duplicates=dup,triangle_misses=out,cursor_valid=(dup==out==0),
                mean_error=max(abs(mean(r[:8])-r[8]) for r in rows),
                pop_error=err(lambda r:pstdev(r)/sqrt(8)),
                sample_error=err(lambda r:stdev(r)/sqrt(8)),
                amplitudes=b[8::10],phase=c[8::10],cursor=a[8::10])


def factor(f):
    return exp(-2j*pi*f/5) if f%5 else 1


def predictions(h,f):
    z = factor(f)
    return [z*h,z*h/(1+(z-1)*h),h,0]


def interval(a,f):
    d = a*abs(factor(f)-1)
    return [a/(1+d),a/abs(1-d) if d!=1 else inf]


def score(person,sign,add):
    rows = observations()
    out = []
    for i in range(5):
        f = i+1
        def h(j):
            t = rows[20+j][person]+(200*add if j>=5 else 0)
            return sign*rows[10+j][person]*exp(-2j*pi*f*t/1000)
        x,y = h(i),h(i+5)
        residual = [p-y for p in predictions(x,f)]
        lo,hi = interval(abs(x),f)
        out.append(dict(hz=f,errors=[abs(v)**2 for v in residual],
                        signed=[[v.real,v.imag] for v in residual],
                        inferred_cursor=[abs(1-x),abs(1-y)],
                        magnitude=[abs(x),abs(y)],bounds=[lo,hi],
                        distance=max(lo-abs(y),abs(y)-hi,0),
                        log_change=abs(log(abs(x)/abs(y)))))
    return dict(flags=[],person=person+1,sign=sign,add=add,observations=out,
                loss=[mean(row["errors"][k] for row in out[:4]) for k in range(4)])
