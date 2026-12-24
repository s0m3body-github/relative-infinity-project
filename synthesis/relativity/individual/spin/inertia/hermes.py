"""Independent tests of the preliminary 2019 eclipse and ellipsoidal timing reductions."""

from fractions import Fraction as F
import io
import json
from itertools import product
from math import sin, radians
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import survey as a
from .limit import I,U,c,r,s,FACTORS,N,power

HERE = a.HERE
SOURCE = dict(previous=a.SOURCE, files={k:sha(HERE/k) for k in
               ("hermes.md","hermes.py","test_hermes.py","ceiling.json")})
CLOCKS = dict(eclipses=(F("9.090"),F("0.023")), harmonic=(F("9.122"),F("0.070")))
ANNUAL = dict(eclipses=(F("0.28688"),F("0.00072")), harmonic=(F("0.2879"),F("0.0022")))
CONVERT = F(10**9,31557600)
PRINTS = {**CLOCKS,**{name+"_annual":(v*CONVERT,e*CONVERT)
                      for name,(v,e) in ANNUAL.items()}}


def pairs(seq):
    return [tuple(F(str(t)) for t in entry) for entry in seq]


TAIL = pairs([(".509",".029"),(".03596",".00091"),(".01319",".00033"),
              ("86.3","1.0"),("617.9","5.8")])
BOXES = dict(brown=pairs([*r.BOX, (616.9,5)]),
             spectra=[(F(".261"),F(".010")),*TAIL],
             light=[(F(".252"),F(".010")),*TAIL])
DOMAINS = ((U//4,U//2),(U//50,3*U//20))
NODES = dict(star=[0,1],strip=list(range(24)))
CASES = dict(calibration=list(BOXES),width=[1,2])
TRIALS = dict(**CASES,tile=list(range(16)))
LEVELS = (8,16,32,64)
KEYS = ("prompt0","prompt","profile","shell","legacy","free","free_shell")


def box(calibration,width):
    return [I(t-width*e,t+width*e) for t,e in BOXES[calibration]]


def band(key,n):
    t,sd = PRINTS[key]
    return t-n*sd,t+n*sd


def frequency(x,radius):
    return 2*c.OSTAR*((radius*radius*radius*c.RS**3)/(c.SOLAR*x)).sqrt()


def knot(star,index):
    lo,hi = DOMAINS[star]
    return lo+(hi-lo)*index//N


def nodes(star,strip):
    key = r.c.orbits.ECLIPSE[star]
    _,times,weights,_ = r.c.orbits.load(key)
    data = {}
    for j in range(strip,N+1,24):
        t = knot(star,j)
        re,im = c.e.phasors(I.raw(t,t),key)
        if abs(complex(re.a/U,im.a/U)-r.c.response.port(t/U,times,weights))>2e-11:
            raise ArithmeticError("tabulated spectrum")
        data[str(j)] = [max(-re.a,re.b),max(-im.a,im.b)]
    return data


def join(kind,grid):
    expected = SOURCE
    if kind == "controls":
        return collect(("j0651-hermes-controls","j0651-hermes-retain"),grid,
                       lambda v:v["sources"]==SOURCE)
    if kind == "nodes" and "reuse" in sys.argv:
        expected = dict(previous=a.SOURCE, files={**SOURCE["files"],
            "hermes.py":"b70e370b141e2ad8077682f6e23d9e36973c36cd708a50788099ab6f69bc0288",
            "test_hermes.py":"5b8850bd3081325a198fbe37dc444271819590238c3b25eaad6ca5095d003823"})
    return collect("j0651-hermes-"+kind,grid,lambda v:v["sources"]==expected)


def tests():
    log = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_hermes")
    run = unittest.TextTestRunner(stream=log).run(suite)
    if not run.wasSuccessful():
        raise ValueError(log.getvalue())
    rows,ids = join("nodes",NODES)
    tables = []
    for j in (0,1):
        steps = [rows[j,i%24]["row"][str(i)] for i in range(N+1)]
        step = -((DOMAINS[j][0]-DOMAINS[j][1])//N)
        pad = -((-c.moment(j)*step**2)//(8*U**2))
        tables.append([[p+pad,q+pad] for p,q in steps])
    return dict(tests=run.testsRun, inputs=ids, tables=tables,
                conversions={k:dict(graph=float(v),converted=float(ANNUAL[k][0]*CONVERT),
                                    difference=float(ANNUAL[k][0]*CONVERT-v),
                                    error=float(ANNUAL[k][1]*CONVERT))
                             for k,(v,e) in CLOCKS.items()})


def cell(b,j,n):
    step = b.b-b.a
    return I.raw(b.a+j*step//n,b.a+(j+1)*step//n)


def radii(star,x,values,table):
    lo,hi = DOMAINS[star]
    out = []
    for radius in values:
        t = frequency(x,radius)
        j = (t.a-lo)*N//(hi-lo)
        k = min(N,1+(t.b-lo)*N//(hi-lo))
        if not (0 <= j <= k <= N and knot(star,j)<=t.a<=t.b<=knot(star,k)):
            raise ValueError("outside grid")
        p,q = zip(*table[j:k+1])
        out.append((max(p),max(q),(radius*radius).b))
    return out


def up(a,b):
    return -((-a)//b)


def scales(data,fac,index):
    multipliers = [FACTORS[name][index] for name in ("profile","shell","legacy")]
    return [(re,im,*[up(k*up(fac*sq,U),U) for k in multipliers]) for re,im,sq in data]


def rates(g,alpha,first,second):
    # All products retain the U scale after upward integer division.
    max2 = second[-1]
    result = dict.fromkeys(KEYS,0)
    result["prompt0"] = g
    for vr,vi,fp,fs,fl in first:
        cap = power(alpha,(vr,vi))
        result["free"] = max(result["free"],up(g*cap,U-fp-max2[2]))
        result["free_shell"] = max(result["free_shell"],up(g*cap,U-fs-max2[3]))
        result["prompt"] = max(result["prompt"],up(g*U,U-fp-max2[2]))
        ends = [(3*U**2+t*vr,t*vi,U-t) for t in (alpha.a,alpha.b)]
        for wr,wi,bp,bs,bl in second:
            if max(fp+bp,fs+bs,fl+bl) >= U:
                raise ArithmeticError("unbounded feedback")
            norm = max((x+z*wr)**2+(y+z*wi)**2 for x,y,z in ends)
            p = up(norm,16*U**3)
            result["profile"] = max(result["profile"],up(g*p,U-fp-bp))
            result["shell"] = max(result["shell"],up(g*p,U-fs-bs))
            result["legacy"] = max(result["legacy"],up(g*p,U-fl-bl))
    return result


def trials(calibration,width,tile):
    parent,ids = join("controls",{})
    tables = parent[()]["row"]["tables"]
    X,Y,A,H,inc,speed = box(calibration,width)
    proj = r.cos_bound((90-inc)*r.PI/180)
    levels = {}
    for n in LEVELS:
        left,right = divmod(tile,4)
        def partitions(x,i):
            return [cell(x,j,n) for j in range(i*n//4,(i+1)*n//4)]
        xs,ys = partitions(X,left),partitions(Y,right)
        aa,hh = [[cell(b,i,n) for i in range(n)] for b in (A,H)]
        first = [radii(0,x,aa,tables[0]) for x in xs]
        second = [radii(1,y,hh,tables[1]) for y in ys]
        best = dict.fromkeys(KEYS,0)
        kept = 0
        for i,x in enumerate(xs):
            for j,y in enumerate(ys):
                root = s.cbrt(x+y)
                alpha,_,_,fac = s.mass_terms(x,y)
                if not (c.SPEED*root*alpha*proj).overlaps(speed):
                    continue
                kept += n*n
                g = (c.A0*x*y/root).b
                computed = rates(g,alpha,scales(first[i],(5*fac/y).b,0),
                                 scales(second[j],(5*fac/x).b,1))
                for k,v in computed.items():
                    best[k] = max(best[k],v)
        levels[str(n)] = dict(kept=kept,excluded=n**4//16-kept,upper96=best)
    return dict(levels=levels,controls=ids)


def velocity(x,y,inc):
    return float(c.SPEED.low)*(x+y)**(1/3)*y/(x+y)*sin(radians(inc))


def clipped(x,inc,lo,hi,speed):
    if velocity(x,lo,inc)>speed:
        return None
    if velocity(x,hi,inc)<=speed:
        return hi
    for _ in range(52):
        mid = (lo+hi)/2
        if velocity(x,mid,inc)>speed:
            hi=mid
        else:
            lo=mid
    return lo


def candidates(calibration,width):
    bounds = [(float(m-width*e+e/10**5),float(m+width*e-e/10**5))
              for m,e in BOXES[calibration]]
    (xl,xh),(yl,yh),(al,ah),(hl,hh),(il,ih),(vl,vh) = bounds
    for i,inc in product(range(65),(il,(il+ih)/2,ih)):
        x = xl+(xh-xl)*i/64
        y = clipped(x,inc,yl,yh,vh)
        if y is None or velocity(x,y,inc)<vl:
            continue
        for a1,h in product((al,(al+ah)/2,ah),(hl,(hl+hh)/2,hh)):
            yield [x,y,a1,h,inc]


def audit(state,values,inputs,law,spin):
    row,point = values
    for v,b in zip([point[k] for k in ("m1","m2","r1","r2","inclination","k1")],inputs,strict=True):
        if not b.a <= v.a <= v.b <= b.b:
            raise ArithmeticError("optical box")
    factor = I(1) if law=="prompt" else row["power"]
    f = row["feedback"]
    if law=="legacy":
        f = sum(a.lim.feedback(*[point[k] for k in ("m1","m2","r1","r2")]))/5
    mag = factor*row["G"]/(1-f*F(spin))
    if not 0 <= spin <= 1:
        raise ArithmeticError("spin-up")
    rate = -float(mag.low)
    clocks = r.clocks(rate)
    return dict(state=state, k1=float(point["k1"].low), k2=float(point["k1"].low)*state[0]/state[1],
                spin=spin,rate=rate,interval96=[mag.a,mag.b],
                residual={k:rate+float(m) for k,(m,_) in PRINTS.items()},
                passes={k:[bool(mag.low >= band(k,n)[0] and mag.high <= band(k,n)[1])
                           for n in (1,2)] for k in PRINTS},
                eight=clocks["eight"]["joint_square"],eleven=clocks["eleven"]["joint_square"])


def witness(calibration,width):
    inputs = box(calibration,width)
    central = [float(t) for t,_ in BOXES[calibration][:5]]
    z = a.quantities(central)
    picked = {}
    tried = 0
    for state in candidates(calibration,width):
        tried += 1
        q = a.quantities(state)
        x,y,rad,h,_ = state
        old = 0.6*(x+y)*(rad*rad/y+h*h/x)/(a.SCALE*(x+y)**(1/3))**2
        for law,b,f in (("prompt",q["G"],q["feedback"]),
                        ("profile",q["G"]*q["power"],q["feedback"]),
                        ("legacy",q["G"]*q["power"],old)):
            for name,(t,err) in CLOCKS.items():
                target = float(t)
                spin = max(0.,min(1.,(1-b/target)/f))
                loss = abs(target-b/(1-f*spin))
                key = name+"/"+law
                score = (round(loss,10),abs(spin-0.5))
                if key not in picked or score < picked[key][0]:
                    picked[key] = (score,state,spin)
    cache,examples = {},{}
    for key,(_,state,spin) in picked.items():
        if tuple(state) not in cache:
            cache[tuple(state)] = a.exact(state)
        v = cache[tuple(state)]
        examples[key] = {law:audit(state,v,inputs,law,spin) for law in ("prompt","profile","legacy")}
    return dict(central=central,central_velocity=velocity(*central[:2],central[-1]),
                central_G=z["G"],central_p=z["power"],central_feedback=z["feedback"],
                tried=tried,witnesses=examples)


def score():
    data,ids = join("trials",TRIALS)
    summary = {}
    for name,width in product(*CASES.values()):
        levels = {}
        for n in LEVELS:
            rows = [data[name,width,i]["row"]["levels"][str(n)] for i in range(16)]
            count = sum(q["kept"] for q in rows)
            if count <= 0 or count + sum(q["excluded"] for q in rows) != n**4:
                raise ArithmeticError("grid")
            best = {k:max(q["upper96"][k] for q in rows) for k in KEYS}
            levels[str(n)] = dict(kept=count,upper96=best,upper={k:v/U for k,v in best.items()})
        caps = {k:min(q["upper96"][k] for q in levels.values()) for k in KEYS}
        margins = {key:{k:[float(band(key,n)[0]-F(v,U)) for n in (1,2)]
                       for k,v in caps.items()} for key in PRINTS}
        summary[name+"/"+str(width)] = dict(levels=levels,upper={k:v/U for k,v in caps.items()},
                                            below_edge=margins)
    return dict(inputs=ids,sources=SOURCE,unit=U,results=summary)


def examples():
    data,ids = join("witness",CASES)
    out = {"/".join(map(str,k)):v["row"] for k,v in data.items()}
    for value in out.values():
        for key,row in value["witnesses"].items():
            if any(z["eleven"] <= r.EC.THRESHOLD[11] for z in row.values()):
                raise ArithmeticError("adverse eclipse control")
    return dict(inputs=ids,sources=SOURCE,unit=U,results=out)


if __name__ == "__main__":
    action,*args = sys.argv[1:]
    if action in ("score","examples"):
        evidence("summary",score() if action=="score" else examples())
    else:
        par = {}
        if action=="nodes":
            par=dict(star=int(args[0]),strip=int(args[1]))
            row=nodes(**par)
        elif action=="controls":
            row=tests()
        elif action=="retain":
            source = HERE/"frequencies.json"
            if sha(source)!="d1020af4d828781eee848526b3c5ab5b1d3ce8c8c47f4f40297a3d83c4c38fcd":
                raise ValueError("checked table")
            row=json.loads(source.read_bytes())
            if len(row["inputs"])!=48 or len(row["tables"])!=2 or any(
                    len(v)!=N+1 for v in row["tables"]):
                raise ValueError("incomplete frequency cover")
        elif action in ("witness","trials"):
            par=dict(calibration=args[0],width=int(args[1]))
            if action=="trials":
                par["tile"]=int(args[2])
                row=trials(**par)
            else:
                row=witness(**par)
        else:
            raise ValueError(action)
        evidence("reading",dict(parameters=par,sources=SOURCE,row=row))
    verdict("diagnostic")
