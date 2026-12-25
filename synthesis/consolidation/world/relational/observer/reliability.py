"""Outward rational bounds. Scaled integer endpoints have unit 10^-18."""
from fractions import Fraction as Q
import json
from math import atan, cos, degrees, isqrt, radians, sqrt
from pathlib import Path
from .alignment import arc, enclose_cos, pi_bounds
from . import isolation_bounds as flight
from .isolation_margin import U, up, rotation
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("test_reliability.py","reuse-protocol.md","reuse-push.json",
    "reuse-failure-protocol.md","reuse-failure-push.json","isolation_bounds.py",
    "isolation_margin.py","alignment.py","observer-isolation-margin.json")]
PARTS = ["tests","alias","uncleared","induction"]+[f"bound-{n}" for n in range(18)]


def position(n,width):
    """Extend the primary-phase window, checking both monotonicity and the series domain."""
    if not 0<=width<=45:
        raise ValueError("outside proof")
    d = Q(width,1000)
    c = flight.rounded(enclose_cos(d))
    s = flight.rounded(enclose_cos(90-d))
    h = isqrt(255*U**2)
    if c[0] <= 16*s[1] or 15*c[0] <= s[1]:
        raise ArithmeticError("phase sign or monotonicity")
    l,r = flight.mul(s,(Q(h,U),Q(h+1,U)))
    candidates = []
    for bounds in ((c[0]-r,c[1]-l),(c[0]+l,c[1]+r)):
        multiplier = flight.rounded(flight.mul(pi_bounds(),tuple(v/4 for v in bounds)))
        for theta in arc(n,4):
            a,b = flight.mul(multiplier,flight.rounded(enclose_cos(theta)))
            candidates.append((flight.series(int(a*U//1))[0],flight.series(int(-(-b*U//1)))[1]))
    return [(f(x[0] for x in candidates),f(x[1] for x in candidates)) for f in (min,max)]


def alias():
    # Bound the sign of (c9-c10)cos(x) - sqrt(255)(c9+c10)sin(x).
    al,ah = enclose_cos(Q(29,5))
    bl,bh = enclose_cos(14)
    h = isqrt(255*U**2)
    def difference(x):
        c,e = enclose_cos(x)
        s,t = enclose_cos(90-x)
        return (float((al-bh)*c-Q(h+1,U)*(ah+bh)*t),
                float((ah-bl)*e-Q(h,U)*(al+bl)*s))
    lo,hi = Q("0.04488702371"),Q("0.04488702373")
    bracket = difference(lo)[0]>0>difference(hi)[1] and hi<Q("0.045")
    a,b = cos(radians(5.8)),cos(radians(14))
    eta = degrees(atan((a-b)/(sqrt(255)*(a+b))))
    values = [flight.lag(9,.99,eta),flight.lag(10,.99,-eta)]
    ok = bracket and abs(eta-.04488702372)<1.e-8 and abs(values[0]+.1376295981)<1.e-8
    return dict(angle=eta,bracket=bracket,signs=[difference(lo),difference(hi)],
                degrees=[str(lo),str(hi)],positions=values,
                flags=[] if ok and abs(values[0]-values[1])<1.e-12 else ["alias"])


def uncleared():
    # Norm bound from sorting the two rotation streams by adjacent interchanges.
    d = max(position(n,45)[1][1] for n in range(18))+U//1000
    limit = Q(43,100)
    bound = pi_bounds()[1]**6*limit**6/20
    b = Q(31,100)
    min_b = 1-b*b/2
    tail = min_b*(min_b-b/(1-b))-b
    ok = d < limit*U and bound<b and tail>0 and tail**2>Q(1,48)
    return dict(upper_d=d,scale=U,norm_bound=float(bound),normalized_tail=float(tail),
                collector_lower=float(2*tail**2),flags=[] if ok else ["all cycles"])


def root(x):
    return isqrt(x.numerator*U**2//x.denominator)


def guarantee(low,high,delta):
    threshold = root(Q(1,24))
    tol = min(root(low)-threshold-1,threshold-root(high)-1)
    t = pi_bounds()[1]*delta/(2*(1-delta))
    cap2 = 2*t*t/(1-t*t/2)**2
    return dict(tolerance_lower=tol,scale=U,invariant_upper=root(cap2)+1,
                speed_error=str(delta),safe=tol>root(cap2)+1)


def induction():
    data = json.loads((HERE/"observer-isolation-margin.json").read_bytes())["audit"]
    group = data["groups"]["3"]
    a,b = (Q(group[k],data["scale"]) for k in ("zero_lower","other_upper"))
    z = guarantee(a,b,Q(3,1000))
    y = guarantee(Q("0.04489487"),Q("0.03810192"),Q(3,1000))
    return dict(exact=z,rounded=y,flags=[] if z["safe"] and y["safe"] else ["induction"])


def trig(x,sine):
    """Enclose cosine or sine at a nonnegative argument by adjacent Taylor sums."""
    if not 0<=5*x<=12*U:
        raise ArithmeticError("angle outside covered arc")
    l = h = a = b = x if sine else U
    for j in range(1,11):
        n = 2*j+int(sine)
        den = U**2*n*(n-1)
        l,h = l*x*x//den,up(h*x*x,den)
        if j%2:
            a -= h
            b -= l
        else:
            if j<10:
                a += l
            b += h
    return a,b


def window(lo,hi,n):
    if hi<=0:
        return 0,0
    left = rotation(3,max(0,lo),n)
    right = rotation(3,hi,n)
    # P never exceeds 2.4 here. cos P decreases and sin P is concave.
    area_lo = area_hi = 0
    for i in range(n):
        wl = max(0,left[i+1][0]-left[i][1])
        wh = right[i+1][1]-right[i][0]
        sl = trig(right[i+1][1],False)[0]
        ql,qh = left[n-i-1][0],right[n-i][1]
        l,r = trig(ql,True),trig(qh,True)
        tl = max(0,min(l[0],r[0]))
        th = min(U,r[1]) if qh*100<=157*U else U
        area_lo += (wl*sl*tl if sl>=0 else wh*sl*th)//(U**2)
        area_hi += up(wh*th,U)
    return 2*max(0,area_lo)**2//U, up(2*area_hi**2,U)


def prove(n):
    a,b = position(n,45)
    lo,hi = a[0]-U//1000,b[1]+U//1000
    # Cover every interval. Refine only pieces that still lack the stronger bound.
    queue = [(lo,hi)]
    record = []
    accepted = []
    for cells in (32,128,512,2048,4096,8192,16384):
        following = []
        for l,r in queue:
            lower,upper = window(l,r,cells)
            strong = lower>4188*U//100000 if n==0 else upper<3666*U//100000
            record.append([l,r,cells,lower,upper,strong])
            if strong or cells==16384:
                accepted.append((lower,upper))
            else:
                mid = (l+r)//2
                following.extend([(l,mid),(mid,r)])
        queue = following
        if not queue:
            break
    low = min(z[0] for z in accepted)
    high = max(z[1] for z in accepted)
    ok = 24*low>U if n==0 else 24*high<U
    strong = low>4188*U//100000 if n==0 else high<3666*U//100000
    return dict(label=n,interval=[lo,hi],scale=U,attempts=record,lower=low,upper=high,
                strong=strong,decision=ok,flags=[] if strong else ["weak" if ok else "open"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_reliability")
    if part.startswith("bound-"):
        return prove(int(part[6:]))
    return {"alias":alias,"uncleared":uncleared,"induction":induction}[part]()


def review(rows):
    z = [rows[f"bound-{n}"] for n in range(18)]
    low,high = z[0]["lower"],max(r["upper"] for r in z[1:])
    proof = guarantee(Q(low,U),Q(high,U),Q(2,10000))
    return dict(lower=low,upper=high,scale=U,tight=proof,
                other=[r["label"] for r in z[1:] if r["upper"]==high],
                coarse=sum(not x[-1] for r in z for x in r["attempts"]),
                flags=[] if proof["safe"] else ["wider phase clearing"])


if __name__=="__main__":
    run("observer-reliability",PARTS,FILES,evaluate,review)
