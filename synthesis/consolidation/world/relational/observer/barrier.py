"""First contact to first separation. No extrapolation from a fixed stop time."""
from math import cos, inf, log, pi, sin, sqrt
from scipy.integrate import solve_ivp
from scipy.special import ellipkm1
from ..reflector.batch import run, tests
from . import catalogue, writer_code

HERE = catalogue.HERE
FILES = catalogue.FILES+writer_code.FILES+[HERE/f for f in (
    "writer_code.py","catalogue.py","test_barrier.py")]
PARTS = ["tests"]+[f"{s}-{j}" for j in range(14) for s in ("pass","turn")]


def duration(v, excess):
    """excess = barrier / incident relative energy - 1."""
    if excess==0:
        return inf
    if excess<0:
        return 4*ellipkm1(-excess)/(pi*v)
    return 4*ellipkm1(excess/(1+excess))/(pi*v*sqrt(1+excess))


def solve(a,v,step):
    def rhs(t,y):
        return y[1], pi*a*sin(pi*y[0])

    def exit_edge(t,y):
        return y[0]**2-1

    # Extend the smooth in-contact field across the edge for root finding only.
    exit_edge.direction = 1
    exit_edge.terminal = True
    z = solve_ivp(rhs,(0,50),(1.,-v),method="DOP853",max_step=step,
                  rtol=2.e-13,atol=2.e-15,events=exit_edge)
    err = max(abs(p*p/4+a*cos(pi*r/2)**2-v*v/4) for r,p in z.y.T)
    edge = 0 if z.status!=1 else (1 if z.y[0,-1]>0 else -1)
    return dict(edge=edge,time=z.t[-1],steps=len(z.t)-1,energy=err)


def probe(j,d):
    wc = float(sum(writer_code.CUTS[j])/2)
    v = writer_code.speeds()[j]
    a = (2/3)*sin(pi*(wc+d)/6)**2
    excess = (8/3)*sin(pi*(2*wc+d)/6)*sin(pi*d/6)/v**2
    exact = duration(v,excess)
    coarse,fine = [solve(a,v,s) for s in (.12,.018)]
    flags = []
    for label,row in (("coarse",coarse),("fine",fine)):
        row["error"] = row["time"]-exact
        if row["edge"]!=(1 if d>0 else -1) or row["energy"]>=1.e-9:
            flags.append(label)
    if abs(fine["error"])>=.001:
        flags.append("time")
    return dict(threshold=wc,speed=v,offset=d,inside=.99<=wc+d<=1.01,exact=exact,
                rate=pi*v/2,limit=2*log(10)/(pi*v),coarse=coarse,fine=fine,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_barrier")
    s,j = part.split("-")
    rows = [probe(int(j),(-1 if s=="pass" else 1)*10.**(-k)) for k in range(3,10)]
    for prev,r in zip(rows,rows[1:]):
        r["increment"] = r["fine"]["time"]-prev["fine"]["time"]
        r["departure"] = r["increment"]-r["limit"]
    flags = [[r["offset"],r["flags"]] for r in rows if r["flags"]]
    if abs(rows[-1]["departure"])>=.001:
        flags.append("tail")
    return dict(series=rows,flags=flags)


def review(rows):
    runs = [r["series"] for r in rows.values() if "series" in r]
    all_rows = [v for series in runs for v in series]
    def span(numbers):
        x = list(numbers)
        return [min(x),max(x)]
    return dict(cases=len(all_rows),outside=sum(not r["inside"] for r in all_rows),
                rates=span(s[-1]["rate"] for s in runs),predicted=span(s[-1]["limit"] for s in runs),
                tail=span(s[-1]["increment"] for s in runs),
                worst_tail=max(abs(s[-1]["departure"]) for s in runs),
                late_times=span(s[-1]["fine"]["time"] for s in runs),
                energy=max(r[k]["energy"] for r in all_rows for k in ("fine","coarse")),
                max_time={k:max(abs(r[k]["error"]) for r in all_rows) for k in ("fine","coarse")},
                flags=[] if len(all_rows)==196 else ["coverage"])


if __name__=="__main__":
    run("observer-barrier",PARTS,FILES,evaluate,review)
