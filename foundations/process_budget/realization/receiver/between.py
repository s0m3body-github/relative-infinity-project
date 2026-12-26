"""Conditional uniform error of the same two collective devices. No continuum inputs assumed."""
from math import comb
from functools import lru_cache
from flint import acb, arb
from . import verify as v, score, price
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = v.D
PARTS = ["tests","lower-1","lower-2"]+[f"{s}-{j}" for s in (1,2) for j in range(4*s)]
FILES = [*(D/t for t in ("between-protocol.md","test_between.py","verify.py","check.json",
                           "price.py","clock.py","score.py","fit.py","fits.json","returns.json","design.json",
                           "targets.json","midpoints.json","targets.py","return_study.py","return_path.py",
                           "manufacture.py","pointer.py","bench.py","recovery.py")),
         *(D.parent/t for t in ("propagation.json","certificate.py","counting.py","five.py","transfer.py",
                                "field.py")),
         "rip_queue/recipes/pointer-between-run.json","rip_queue/recipes/pointer-between-score.json",
         "rip_queue/studies/pointer-between.json"]
STEP = arb.pi()/256


def quantum(n):
    def moment(j):
        return sum(arb(comb(n,k)*2**(n-k)*(3*k-n)**j) for k in range(n+1))/3**(n+j)
    return moment(8).sqrt()+4*(moment(2)*moment(6)).sqrt()+3*moment(4)


@lru_cache(None)
def controls(start):
    # Four Bernstein coefficients of each Lagrange basis vector on a subinterval.
    identity = [[arb(int(i==j)) for i in range(4)] for j in range(4)]
    slope = [[-11,18,-9,2],[-2,-3,6,-1],[1,-6,3,2],[-2,9,-18,11]]
    a,b = identity[start:start+2]
    mats = [a,[p+arb(t)/18 for p,t in zip(a,slope[start])],
            [p-arb(t)/18 for p,t in zip(b,slope[start+1])],b]
    # Subdivide twice without floating sampling.
    groups = [mats]
    for _ in range(2):
        new = []
        for g in groups:
            tri = [g]
            for j in range(3):
                tri.append([[(p+q)/2 for p,q in zip(left,right)]
                            for left,right in zip(tri[-1],tri[-1][1:])])
            new.extend([[h[0] for h in tri],[h[-1] for h in reversed(tri)]])
        groups = new
    return [w for g in groups for w in g]


def envelope(values,start,margin):
    return max((abs(sum(a*b for a,b in zip(w,values,strict=True)))+
                margin*sum(map(abs,w))).upper() for w in controls(start))


def knot(key,k,j):
    n = score.read("fits.json")["results"][key]["n"]
    powers = v.effects(key)
    phase = acb(0,(k-224)*STEP).exp()
    z = [arb(comb(n,i)).sqrt()*((2+phase)/3)**(n-i)*
         ((phase-1)*arb(2).sqrt()/3)**i for i in range(len(powers[0]))]
    p = sum(sum(a.conjugate()*h[i][l]*b for i,a in enumerate(z) for l,b in enumerate(z)).real
            for x,h in zip((18,30,42,54,66),powers) if abs(x-24-12*(j%4))<12)
    return p/int(key[-1])


def assess(r,j):
    key = f"joint-{r}"
    n = score.read("fits.json")["results"][key]["n"]
    a = score.read("returns.json")["results"]["old-"+key]["arrival"]
    tail = arb(2*sum(comb(720,t) for t in range(a)))/2**720
    y = [arb(str(v.readings(90,k,r)[j])) for k in range(208,241)]
    diff = [knot(key,k,j)-y[k-208] for k in range(208,241)]
    diag = max(abs(sum((-1)**i*comb(4,i)*v for i,v in enumerate(y[k:k+5]))/STEP**4).upper()
               for k in range(29))
    def profile(err,curvature):
        rem = (quantum(n)+curvature)*STEP**4/24+tail
        bounds = []
        for i in range(32):
            left = max(0,min(i-1,29))
            bounds.append((envelope(diff[left:left+4],i-left,arb(err))+rem).upper())
        return dict(error=float(max(bounds)),intervals=[i for i,x in enumerate(bounds) if not x<arb(".01")])
    trial = profile(".00006",100000)
    return dict(quantum=float(quantum(n)),fourth_difference=float(diag),target=trial,
                smaller=profile(".00001",100000),large=profile(".001",1000000),
                flags=trial["intervals"]+(["difference"] if diag>100000 else []))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_between")
    s,j = part.split("-")
    if s=="lower":
        z = price.check(score.read("fits.json")["results"]["joint-"+j])
        return dict(**z,tolerances={q:z["grids"]["90"]["allowance"]>float(q)
                                    for q in (".00001",".00006")})
    return assess(int(s),int(j))


def review(rows):
    out = {}
    for r in (1,2):
        group = [rows[f"{r}-{j}"] for j in range(4*r)]
        out[str(r)] = dict(nominal=max(z["target"]["error"] for z in group),
                           tighter=max(z["smaller"]["error"] for z in group),
                           adverse=max(z["large"]["error"] for z in group),
                           fourth=max(z["fourth_difference"] for z in group),
                           lower=rows[f"lower-{r}"]["tolerances"])
    return dict(tests=rows["tests"]["tests"],conditional=out,flags=[])


if __name__=="__main__":
    run("pointer-between",PARTS,FILES,evaluate,review)
