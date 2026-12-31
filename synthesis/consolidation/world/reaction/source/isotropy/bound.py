"""Independent check of a proposed proof that positive links cannot cancel the second-order lag.

An outside reviewer proposed on 31 December 2026 that inf M4 max S = 36 (1 - sin a / a) with tan a = a,
and that the direction-averaged lag coefficient is at least 1/120. This module rebuilds each finite step
from the statements in the note, without the reviewer's program, and adds numerical cross-checks.
"""
from fractions import Fraction as F
from itertools import permutations,product
import json
from math import comb,cos,pi,sin,sqrt
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict

HERE = Path(__file__).parent
SOURCES = {"bound.py":sha(HERE/"bound.py")}
INDEX = HERE.parents[5]/"foundations/agency/aspect/index"


def alpha():
    lo,hi = pi,1.5*pi
    for _ in range(80):
        a = (lo+hi)/2
        lo,hi = (lo,a) if a*cos(a)-sin(a)>0 else (a,hi)
    return a


def scalar_inequality():
    """g(x) = 1 - sinc(a sqrt x) >= A x (2 - x), by the sign of g''' on [0,2] and directly on a grid."""
    a = alpha()
    A = 1-sin(a)/a
    # g = sum_{j>=1} (-1)^(j+1) z^j/(2j+1)!, z = a^2 x. Third derivative in x, divided by a^6/840, in u = z/45.
    c = [F(1)]
    for i in range(7):
        c.append(-45*c[-1]/(2*(i+1)*(2*i+9)))
    bern = [sum(c[j]*F(comb(i,j),comb(7,j)) for j in range(i+1)) for i in range(8)]
    x = np.linspace(1e-9,6,600001)
    gap = 1-np.sinc(a*np.sqrt(x)/pi)-A*x*(2-x)
    return dict(alpha=a,A=A,bound=36*A,z_at_x_2=2*a*a,z_below_45=bool(2*a*a<45),
                tail_ratio_at_first_dropped_term=45/(2*8*(2*7+9)),
                bernstein=[str(b) for b in bern],bernstein_minimum=str(min(bern)),bernstein_positive=bool(min(bern)>0),
                grid_minimum_gap=float(gap.min()),grid_gap_at_1=float(1-np.sinc(a/pi)-A),
                moment_identity="sum w x = 36/m and sum w x^2 = 36/m with R^2 = m/6 give Z >= 36 A / m")


def mean_symbol(d,c):
    """6/n times the average of 1 - cos(k.d) over signs and permutations of k, by direct trigonometry."""
    t = np.arccos(np.array(c,float))
    n = sum(x*x for x in d)
    vals = [np.prod([cos(x*y) for x,y in zip(d,p)]) for p in permutations(t)]   # sign average of cos(k.d)
    return 6/n*(1-float(np.mean(vals)))


def lag_certificate():
    rows = [(6,8,24,2,[(-1,-1,-1)]),(8,12,12,2/3,[(-1,-1,1)]),(12,17,36/5,4/15,[(-1,1/5,1)]),
            (17,23,51/10,11/80,[(-1,4/5,4/5),(0,0,0)])]   # cosines, so the second vector is (pi/2,pi/2,pi/2)
    printed = [[12,0,4,0,12/5,0],[8,4,0,0,8/5,4/3],[28/5,4,12/5,24/25,28/25,52/75],
               [27/5,87/25,66/25,93/50,657/625,121/125]]
    types = sorted({tuple(sorted(d)) for d in product(range(8),repeat=3) if any(d)},key=lambda d:sum(x*x for x in d))
    out = []
    for (lo,hi,a,b,cs),line in zip(rows,printed):
        H = {d:float(np.mean([mean_symbol(d,c) for c in cs])) for d in types}
        slack = {d:H[d]-(a-6*b*sum(x*x for x in d)) for d in types}
        short = [H[d] for d in types if sum(x*x for x in d)<=6]
        ends = [(m-2)*(a-b*m) for m in (lo,hi)]
        out.append(dict(range=[lo,hi],printed_values_match=bool(np.allclose(short,line,atol=1e-9)),
                        smallest_slack_over_all_types_to_reach_7=float(min(slack.values())),
                        intercept_nonpositive_from_n_7=bool(a-42*b<=1e-12),endpoint_products=ends,
                        endpoints_reach_40=bool(min(ends)>=40-1e-9)))
    a = alpha()
    return dict(rows=out,large_m=dict(statement="m >= 23 gives (m-2) Z >= 36 A (m-2)/m",
                                      value_at_23=36*(1-sin(a)/a)*21/23,above_40=bool(36*(1-sin(a)/a)*21/23>40)),
                reduction="L = m/240 - h^2/24 and h^2 Z <= 4 give L >= (m - 40/Z)/240, so (m-2) Z >= 40 gives L >= 1/120")


def scan(links,weights,count=48):
    g = pi*np.arange(count+1)/count
    k = np.stack(np.meshgrid(g,g,g,indexing="ij"),axis=-1).reshape(-1,3)
    best = 0.
    for part in np.array_split(k,max(1,len(k)*len(links)//4_000_000)):
        best = max(best,float(((1-np.cos(part@links.T))@weights).max()))
    return best


def stencils():
    ds = np.array([d for d in product((-1,0,1),repeat=3) if any(d)])
    out = {}
    for name,abc in (("minimum_mean_lag",(1/4,1/8,1/16)),("isotropic_quartic",(1/3,1/6,0.))):
        w = np.array([abc[int((d**2).sum())-1] for d in ds])
        m = float((w*(ds**2).sum(axis=1)**2).sum())
        Z = scan(ds,w,96)
        second = (w[:,None,None]*ds[:,:,None]*ds[:,None,:]).sum(axis=0)
        out[name] = dict(second_moment_is_twice_identity=bool(np.allclose(second,2*np.eye(3))),m=m,Z=Z,product=m*Z,
                         lag_at_limiting_step=m/240-(4/Z)/24,
                         cubic_defect=float((w*(ds[:,0]**4-3*ds[:,0]**2*ds[:,1]**2)).sum()))
    return out


def rounded_sphere(R,points=60000):
    """Weights from rounding a uniform sphere of radius R to integer links, symmetrised over the cube group."""
    i = np.arange(points)+.5
    z,phi = 1-2*i/points,pi*(1+sqrt(5))*i
    X = R*np.stack([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z],axis=1)
    f,t = np.floor(X),X-np.floor(X)
    acc = {}
    for corner in product((0,1),repeat=3):
        c = np.array(corner)
        w = np.prod(np.where(c,t,1-t),axis=1)
        for d,x in zip(map(tuple,(f+c).astype(int)),w):
            key = tuple(sorted(map(abs,d)))
            acc[key] = acc.get(key,0.)+x
    links,weights = [],[]
    for key,x in acc.items():
        orbit = sorted({tuple(s*v for s,v in zip(sg,p)) for p in permutations(key) for sg in product((-1,1),repeat=3)})
        links += orbit
        weights += [x/len(orbit)]*len(orbit)
    links,weights = np.array(links,float),np.array(weights)
    n2 = (links**2).sum(axis=1)
    weights *= 6/(weights*n2).sum()
    m = float((weights*n2*n2).sum())
    Z = scan(links,weights,40)
    A = 1-sin(alpha())/alpha()
    return dict(radius=R,links=len(links),m=m,Z=Z,product=m*Z,lower=36*A,upper=36*A*(1+12/R**2),
                above_lower=bool(m*Z>=36*A-1e-6),below_upper=bool(m*Z<=36*A*(1+12/R**2)))


def two_units():
    out = {}
    for name,loop in (("replacement",0),("crossed",1)):
        score,d = 0,(1,0)
        for t in range(1,512):
            d = (loop*d[1],loop*d[0])
            score += t*d[0]*(t>4)
        hit = {eta:0. for eta in (0.,.1,.5)}
        for x,y,u,v,r,s in product((0,1),repeat=6):
            x1,y1 = u^(loop*y),v^(loop*x)
            x2 = r^(loop*y1)
            for eta in hit:
                hit[eta] += ((1-eta) if x2^v^r==x else eta)/64
        uniform = all(sorted((u^(loop*y),v^(loop*x)) for u,v in product((0,1),repeat=2))==sorted(product((0,1),repeat=2))
                      for x,y in product((0,1),repeat=2))
        out[name] = dict(duration_score=score,next_state_uniform_from_every_state=uniform,
                         decoding_accuracy_by_parity_error={str(k):v for k,v in hit.items()})
    return out


def ranking():
    z = json.loads((INDEX/"ranking_results.json").read_bytes())
    ten = [s for s,t in z["tiers"].items() if t]
    same = {}
    for g,t in z["by_core_gain"].items():
        a,b = t["duration"]["values"],t["late_returns"]["values"]
        same[g] = all((a[p]>a[q])==(b[p]>b[q]) for p in ten for q in ten if p!=q)
    r = z["raw"]["self_loops:0.6"]
    return dict(duration_and_late_returns_order_ten_states_identically=same,
                self_loops_gain_0_6=dict(won=r["won"],duration=r["duration"]),
                factorisation_exact=bool(not(r["won"]==0 and r["duration"]>0)))


if __name__=="__main__":
    evidence("summary",dict(sources=SOURCES,scalar_inequality=scalar_inequality(),lag=lag_certificate(),stencils=stencils(),
                            rounded_spheres=[rounded_sphere(R) for R in (2,3,4,6,8,10)],two_units=two_units(),ranking=ranking(),
                            scope="A second implementation of the finite steps of the reviewer's note. The Bernstein certificate is exact. "
                                  "The lag rows, stencils and rounded spheres are floating point with zone scans. The analytic steps "
                                  "(spherical average, aliasing bound, concavity) are read and not machine-checked."))
    verdict("diagnostic")
