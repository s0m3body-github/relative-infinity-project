"""Small residuals from decimal panel quadrature, independent of the array solver."""
from decimal import Decimal as D, localcontext
from functools import lru_cache
from math import cos, pi

PI = D("3.141592653589793238462643383279502884197169399375105820974944")
ORDERS = (32, 48)
PITCHES = (16, 32, 64, 128, 256)


@lru_cache(None)
def rule(n):
    """Gauss-Legendre on [-1,1]. Float cosines only seed Newton iteration."""
    nodes = []
    for i in range(n//2):
        x = D(cos(pi*(i+.75)/(n+.5)))
        for _ in range(12):
            p, q = D(1), x
            for j in range(2, n+1):
                p, q = q, ((2*j-1)*x*q - (j-1)*p)/j
            slope = n*(p-x*q)/(1-x*x)
            step = q/slope
            if abs(step) < D("1e-43"):
                break
            x -= step
        else:
            raise ArithmeticError("Legendre root")
        w = 2/((1-x*x)*slope*slope)
        nodes.extend(((x, w), (-x, w)))
    if len(nodes) != n or abs(sum(w for _, w in nodes)-2) > D("1e-39"):
        raise ArithmeticError("Gauss rule")
    return nodes


def panels(edges, n):
    for a, b in zip(edges, edges[1:]):
        mid, radius = (a+b)/2, (b-a)/2
        for x, w in rule(n):
            yield mid+radius*x, radius*w


def sine(x):
    # All arguments here have magnitude below 1.7.
    y = term = x
    z = -x*x
    for j in range(2, 60, 2):
        term *= z/(j*(j+1))
        y += term
        if abs(term) < D("1e-49"):
            return y
    raise ArithmeticError("sine")


def symbol(t, order):
    s = sine(t/2)
    u = s*s
    return 2*s*(1+u/6+(3*u*u/40 if order == 6 else 0))


@lru_cache(None)
def coefficients(n=48):
    """Spatial and temporal terms. Rationalize 1-v near zero."""
    with localcontext() as ctx:
        ctx.prec = 52
        a = b = D(0)
        for t, w in panels([D(0), PI/2, PI], n):
            u = sine(t/2)**2
            v = (1-u).sqrt()*(1+u/2+3*u*u/8)
            deficit = u**3*(40+15*u+9*u*u)/(64*(1+v))
            weight = w*deficit/symbol(t, 6)**5
            a += weight*(1+5*v)
            b += weight
        edge = symbol(PI, 6)**-4
        return (a+edge)/(16*PI), (b-edge/4)/(16*PI)


def continuum(m, M, n, Q=D("0.5")):
    """Integrate the triangle's second Feynman parameter analytically."""
    N = Np = numerator = D(0)
    mass = [D(0), D(0)]
    mixed = [D(0), D(0)]
    for z, w in panels([D(i)/16 for i in range(17)], n):
        b = z*(1-z)
        a = z*m*m+(1-z)*(1-m)**2-b*M*M
        t = w*b/a**2/(4*PI)
        N += t
        Np += 2*t*b/a
        for i, factor in enumerate((2*z*m, 2*(1-z)*(1-m))):
            mass[i] -= w*factor/a**2/(4*PI)
            mixed[i] -= 2*t*factor/a
        c = Q*Q*z*z/4
        r = (c/(a+c)).sqrt()
        atanh = ((1+r)/(1-r)).ln()/2
        numerator += w*b*(1/((a+c)*a)+atanh/(r*(a+c)**2))/(8*PI)
    return N, Np, [x/y for x, y in zip(mixed, mass)], numerator/N


def zone(inv, n):
    edges = [D(i)/16 for i in range(33)]
    while 2*edges[-1] < PI*inv:
        edges.append(2*edges[-1])
    edges.append(PI*inv)
    for k, w in panels(edges, n):
        yield k, w/(2*PI)
        yield -k, w/(2*PI)


def kernel(m, M, inv, order, P, n, breit=False):
    """Relative momentum is centered except for the common Breit spectator."""
    out = []
    for k, w in zone(inv, n):
        offset = D(0) if breit else P/2
        a = (m*m+(inv*symbol((P-offset-k)/inv, order))**2).sqrt()
        b = ((1-m)**2+(inv*symbol((offset+k)/inv, order))**2).sqrt()
        d = a+b
        base = d*d-M*M-P*P
        if base <= 0:
            raise ArithmeticError("continuum target outside bound branch")
        out.append((w*d/(2*a*b), base, a, b))
    return out


def moments(rows, m, shift):
    norm = p1 = p2 = D(0)
    for f, w0, a, b in rows:
        w = w0-shift
        if w <= 0:
            raise ArithmeticError("pole crossed a level")
        u = f/(w*w)
        norm += u
        d = a+b
        p1 += u*m*(2*d/a + w*b/(a*a*d))
        p2 += u*(1-m)*(2*d/b + w*a/(b*b*d))
    return norm, p1, p2


def pole(rows, target, time):
    """Solve for E²-M²-P² directly. Keep the temporal derivative in the residue."""
    r = D(0)
    for _ in range(10):
        value = norm = D(0)
        for f, w, _, _ in rows:
            y = f/(w-r)
            value += y
            norm += y/(w-r)
        change = (target+time*r-value)/(norm-time)
        r += change
        if abs(change) < D("1e-40"):
            return r
    raise ArithmeticError("pole residual")


def sample(m, M, inv, order, P, n, charge=False):
    a, t = coefficients(n)
    h = D(1)/inv
    k2 = (2*inv*sine(P*h/2))**2
    rest = kernel(m, M, inv, order, D(0), n)
    moving = kernel(m, M, inv, order, P, n, charge)
    level = sum(f/w for f, w, _, _ in rest)
    n0, x0, y0 = moments(rest, m, D(0))
    scale = P*P*h**4
    if charge:
        terms = {"space": (a, 0), "both": (a, t)}
    elif order == 4:
        terms = {"plain": (0, 0)}
    else:
        terms = {"plain": (0, 0), "space": (a, 0), "opposite": (-a, 0)}
    values = {}
    for name, (spatial, temporal) in terms.items():
        time = temporal*h**4
        # The constant absorbs time*M² at rest.
        rhs = level+spatial*h**4*k2+time*(P*P-k2)
        r = pole(moving, rhs, time)
        norm, x, y = moments(moving, m, r)
        if charge:
            vertex = D(0)
            for (f, u, e, b), (_, v, ep, _) in zip(moving[::2], moving[1::2]):
                w = f*2*e*b/(e+b)
                vertex += w*(e+ep+2*b)/(b*(e+ep)*(u-r)*(v-r))
            values[name] = (vertex-time)/(norm-time)
        else:
            ratio = (n0-time)/(norm-time)
            values[name] = [z/scale for z in (r, ratio*x/x0-1, ratio*y/y0-1, ratio-1)]
    if not charge:
        values["elementary"] = (inv*symbol(P*h, order)-P)/(h**order*P**(order+1))
    return values


def compare(m, M, kind, P, n):
    a, t = coefficients(n)
    N, Np, mixed, ff = continuum(m, M, n)
    order = 4 if kind == "fourth" else 6
    factor = D(9)/(1024*PI) if order == 4 else a
    target = [-factor/N, *(factor*(Np-N*z)/N**2 for z in mixed), factor*Np/N**2]
    grid = []
    for inv in PITCHES:
        readings = sample(m, M, inv, order, P, n, kind == "charge")
        if kind == "charge":
            readings = {k: (v-ff)*inv**4 for k, v in readings.items()}
        grid.append(readings)

    last, prev = grid[-1], grid[-2]
    tests = {}

    def record(label, actual, expected, scale, tol):
        tests[label] = dict(value=float(actual), predicted=float(expected),
                            fraction=float((actual-expected)/abs(scale)), tolerance=tol)

    if kind == "charge":
        prediction = t*(1-ff)/N
        record("space", last["space"], prediction, prediction, .02)
        record("both", last["both"], 0, prediction, .02)
    else:
        slope = [(x-y)/D(2).ln() for x, y in zip(last["plain"], prev["plain"])]
        last["slope"] = slope
        if order == 4:
            for i, key in ((0, "R"), (3, "lambda")):
                record(key, slope[i], target[i], target[i], .004)
        else:
            coeff = -D(5)/7168
            record("elementary", last["elementary"], coeff, coeff, .001)
            for law, multiplier in (("plain", 1), ("space", 0), ("opposite", 2), ("slope", 0)):
                for i, name in enumerate(("R", "m1", "m2", "lambda")):
                    record(law+"-"+name, last[law][i], target[i]*multiplier,
                           target[3 if i else 0], .01)
    return dict(order=n, A=str(a), T=str(t), N=str(N), form=str(ff), tests=tests,
                levels={str(inv): {k: list(map(str, v)) if isinstance(v, list) else str(v)
                                    for k, v in row.items()} for inv, row in zip(PITCHES, grid)})


def series(case, kind, momentum):
    m, M = (D(".2"), D(".98")) if case == "light" else (D(".5"), D(".995"))
    P = D(momentum)
    with localcontext() as ctx:
        ctx.prec = 52
        coarse, fine = (compare(m, M, kind, P, n) for n in ORDERS)
    flags = []
    for name, trial in fine["tests"].items():
        gap = abs(trial["fraction"] - coarse["tests"][name]["fraction"])
        trial["refinement"] = gap
        if gap > trial["tolerance"]/10:
            flags.append(name+" quadrature")
        if abs(trial["fraction"]) > trial["tolerance"]:
            flags.append(name+" forecast")
    return dict(m1=str(m), M=str(M), P=momentum, kind=kind,
                coarse=coarse, fine=fine, flags=flags)
