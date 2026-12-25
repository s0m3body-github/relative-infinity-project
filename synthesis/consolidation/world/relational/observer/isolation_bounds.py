"""Bounds and a reduced calculation, independent of the many-body simulator."""
from fractions import Fraction as Q
from math import ceil, cos, floor, isqrt, log2, pi, radians, sin, sqrt
from pathlib import Path
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from ..reflector.batch import run, tests
from .alignment import arc, enclose_cos, pi_bounds

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("alignment.py", "test_isolation_bounds.py",
                                 "isolation-protocol.md", "isolation-push.json")]
BENCH = {0: .41408477, 1: .37861447, 2: .26672740, 7: -.10871978,
         9: -.13917266, 10: -.13545013, 17: .33817114, 18: .41408477}
GAPS = {0: .00251688, 20: .00139549, 25: .00111513, 28: .00094692, 30: .00083477}
SCALE = 10**18
PARTS = (["tests", "phase-limit"] + [f"gap-{i}" for i in GAPS]
         + [f"power-{k}-{j}" for k in (1, 3) for j in range(3, 11)]
         + [f"read-{k}-{n}" for k in (1, 3) for n in range(19)]
         + [f"robust-{k}-{n}" for k in (1, 3) for n in (0, 9)])


def lag(n, gain=1., eta=0.):
    # Direct flight time in r. eta is a signed phase error in degrees.
    t = radians(eta)
    m = pi/4*cos(radians(20*n*gain-4))*(cos(t)-sqrt(255)*sin(t))
    return quad(lambda r: 1/sqrt(1-m*cos(pi*r/2)**2)-1, 0., 1.,
                epsabs=1.e-13, epsrel=1.e-13)[0]


def mul(x, y):
    p = [a*b for a in x for b in y]
    return (min(p), max(p))


def rounded(x):
    return Q(floor(x[0]*SCALE), SCALE), Q(ceil(x[1]*SCALE), SCALE)


def series(m):
    """Integer enclosure of 2K(m)/pi - 1. m is in units of 10^-18."""
    if abs(m)*5 > 4*SCALE or 5*SCALE*4**221 >= 5**221:
        raise ArithmeticError("geometric series tail")
    lo = hi = SCALE
    a = b = 0
    for j in range(1, 221):
        num, den = m*(2*j-1)**2, SCALE*(2*j)**2
        l, h = lo*num, hi*num
        lo, hi = min(l,h)//den, -(-max(l,h)//den)
        a += lo
        b += hi
    return a-1, b+1


def box(n, milli):
    # Only small unknown phases, where the sine of the prepared phase is
    # positive and decreases with eta. The two uncertainties are independent.
    if not 0 <= milli <= 30:
        raise ValueError("outside the certified phase range")
    d = Q(milli)/1000
    c = rounded(enclose_cos(d))
    s = rounded(enclose_cos(90-d))
    h = isqrt(255*SCALE**2)
    u, v = mul(s, (Q(h, SCALE), Q(h+1, SCALE)))
    l, r = arc(n, 4)
    # Enclose each endpoint separately including phase endpoint rounding.
    signs = [((c[0]-v)/4, (c[1]-u)/4), ((c[0]+u)/4, (c[1]+v)/4)]
    values = []
    for factor in signs:
        for phi in (r, l):
            a, b = mul(rounded(mul(pi_bounds(), factor)), rounded(enclose_cos(phi)))
            values.append((series(floor(a*SCALE))[0], series(ceil(b*SCALE))[1]))
    return [(f(x[0] for x in values), f(x[1] for x in values)) for f in (min, max)]


def gap(milli):
    boxes = [box(n, milli) for n in range(18)]
    order = sorted(range(18), key=lambda i: boxes[i][0][0])
    pairs = []
    for i, j in zip(order, order[1:]):
        a, b = boxes[i][1], boxes[j][0]
        pairs.append((b[0]-a[1], b[1]-a[0], i, j))
    lo, hi, i, j = min(pairs)
    if not all(other[0] > hi for other in pairs if other[2:] != (i, j)):
        raise ArithmeticError("unresolved limiting pair")
    if lo*1000 <= SCALE <= hi*1000:
        raise ArithmeticError("unresolved threshold")
    return dict(phase_degrees=float(Q(milli)/1000), order=order, pair=[i,j],
                bounds_scaled=boxes, scale=SCALE, minimum=[lo/SCALE,hi/SCALE],
                separated=lo*1000>SCALE)


def overlap(d, v):
    """Solve the scaled equations on the full overlap, x in [-1,1]."""
    if d <= 0.:
        return 0.
    if d >= 1.:
        raise ValueError("wrong ordering of contact ends")
    def rhs(x, z):
        s, a, c = z
        p = pi/(2*v)*(sin(pi*d*(1+x)/2)/d)**2
        q = pi/(2*v)*(sin(pi*d*(1-x)/2)/d)**2
        return -d**6*p*a, p*s-d**6*q*c, q*a
    sol = solve_ivp(rhs, (-1.,1.), (1.,0.,0.), method="DOP853",
                    atol=2.e-14, rtol=2.e-13, max_step=.08)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return 2*(d**6*sol.y[2,-1])**2


def ordered(d, v, steps):
    """Unscaled product of exact simultaneous rotations at slice midpoints."""
    if d <= 0.:
        return 0., 0.
    ds = 2*d/steps
    k = pi/(2*v)
    s, h, c = 1., 0., 0.
    for i in range(steps):
        x = (i+.5)*ds
        p = k*ds*sin(pi*x/2)**2
        q = k*ds*sin(pi*(2*d-x)/2)**2
        r = sqrt(p*p+q*q)
        a = sin(r)/r
        b = 2*(sin(r/2)/r)**2
        dh = p*s-q*c
        area = a*h+b*dh
        s, h, c = s-p*area, h*cos(r)+a*dh, c+q*area
    # Norm bound for piecewise constant approximation, before roundoff.
    return c, k*sqrt(2)*(pi/2)*(2*d)**2/(4*steps)


def power(k, j):
    d, v = 2.**-j, 1./k
    c, _ = ordered(d, v, 8192)
    actual = overlap(d, v)
    control = [overlap(x, v) for x in (-d, 0.)]
    expected = pi**6/(180*v*v)*d**6
    # Dyson terms beyond second order start at four. Bound the total
    # generator norm integral by twice the integral of a quadratic edge.
    b = 2*pi/(2*v)*(pi**2/4)*(2*d)**3/3
    tail = b**4/24/(1-b/5)/expected
    bounds = [(1-(pi*d)**2/6)**4-tail, 1+tail]
    ratio = actual/(2*expected**2)
    flags = []
    if not bounds[0] <= sqrt(ratio) <= bounds[1] or any(control):
        flags.append("edge bound")
    if abs(2*c*c/actual-1) >= 1.e-6:
        flags.append("independent product")
    return dict(d=d, v=v, action=actual, normalized=ratio, ordered_action=2*c*c,
                amplitude_bounds=bounds, nonpositive=control, flags=flags)


def nominal(k, n):
    d,v = lag(n),1./k
    c,err = ordered(d, v, 32768)
    direct = overlap(d, v)
    bounds = [2*max(abs(c)-err,0.)**2, 2*(abs(c)+err)**2]
    flags = []
    if n in BENCH and abs(d-BENCH[n])>=1.e-7:
        flags.append("displacement forecast")
    if abs(direct-2*c*c)>2.e-8 or not bounds[0] <= direct <= bounds[1]:
        flags.append("ordered rotations")
    if n in (0,18):
        l,h = (.00084,.00092) if k==1 else (.058,.067)
        if not l <= bounds[0] <= bounds[1] <= h:
            flags.append("transfer interval")
    if n==9 and direct!=0.:
        flags.append("absent overlap")
    return dict(d=d,v=v,action=direct,ordered_action=2*c*c,action_bounds=bounds,
                margin=2*direct/3-v*v/4,flags=flags)


def robust(k, n):
    # Include the full ±0.030° and writing boxes. Operator norm stability
    # over both paths uses the total variation 2 of each contact.
    low, high = box(n,30)
    a, b = low[0]/SCALE, high[1]/SCALE
    v = 1./k
    if b<=0:
        lo = hi = 0.
    else:
        step = (b-a)/64
        lo, hi = 2.,0.
        for i in range(64):
            c, err = ordered(a+(i+.5)*step, v, 4096)
            delta = err+4*(pi/(2*v))*step/2
            lo = min(lo, 2*max(0.,abs(c)-delta)**2)
            hi = max(hi, 2*(abs(c)+delta)**2)
    target = 3*v*v/8
    success = (lo>target if k==3 and n==0 else hi<target)
    return dict(d=[a,b], action_bounds=[lo,hi], threshold=target,
                flags=[] if success else ["uncertified binary margin"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_isolation_bounds")
    if part=="phase-limit":
        centre = brentq(lambda d: lag(10,.99,-d)-lag(9,.99,d)-.001, .025,.028)
        brackets = [gap(Q(round(centre*10**10)+i,10**7)) for i in (-2,2)]
        ok = [z["separated"] for z in brackets]==[True,False] and abs(centre-.02705)<.00002
        return dict(centre=centre,brackets=brackets,flags=[] if ok else ["threshold"])
    if part.startswith("gap-"):
        m = int(part.split("-")[1])
        z = gap(m)
        a,b = lag(9,.99,m/1000),lag(10,.99,-m/1000)
        ok = (z["pair"]==[9,10] and z["separated"]==(m<=25) and
              abs(z["minimum"][0]-GAPS[m])<1.e-7 and abs(b-a-z["minimum"][0])<1.e-12)
        return dict(**z,witness=[a,b],midpoint=(a+b)/2,flags=[] if ok else ["gap"])
    task,k,n = part.split("-")
    return {"power":power, "read":nominal, "robust":robust}[task](int(k),int(n))


def review(rows):
    flags, powers, actuated = [],{},{}
    for k in (1,3):
        data = [rows[f"power-{k}-{j}"] for j in range(3,11)]
        slopes = [log2(a["action"]/b["action"]) for a,b in zip(data,data[1:])]
        powers[str(k)] = dict(slopes=slopes,last_ratio=data[-1]["normalized"])
        if abs(slopes[-1]-12)>=.001 or abs(data[-1]["normalized"]-1)>=.001:
            flags.append("power")
        actuated[str(k)] = [n for n in range(19) if rows[f"read-{k}-{n}"]["margin"]>0]
    return dict(powers=powers,actuated=actuated,flags=flags)


if __name__=="__main__":
    run("observer-isolation-bounds", PARTS, FILES, evaluate, review)
