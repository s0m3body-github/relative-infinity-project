"""Validated Taylor transfers. Analytic remainder bounds and contours in proof.md."""
from functools import lru_cache

from flint import acb, arb, arb_series, ctx

BITS = 160
DEG = 50
ctx.prec = BITS
ctx.cap = DEG+1
ZERO = acb(0)
ONE = acb(1)
ORIGIN = acb(".244", ".074")
R = arb(".04")
DFT = 32
ORDER = 22
PANELS = 128
AXES = 64
YLO, YHI = arb("-.981"), arb("-.831")


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def noise(rad):
    err = arb(0, rad)
    return acb(err, err)


def text(z):
    return [z.real.str(32), z.imag.str(32)]


@lru_cache(None)
def panels():
    # Coordinate from the left edge. Six equal panels per dyadic octave.
    result = []
    for k in range(-5, 2):
        width = arb(2)**k/6
        for j in range(6):
            x = arb_series([-4+(6+j)*width, width], prec=DEG+1)
            g = (-1/(1-x*x/16)).exp()
            result.append((width, g))
    return result


@lru_cache(None)
def normalize():
    integral = arb(0)
    tail = arb(1)/(4*5**DEG)
    for width, g in panels():
        y = g*g
        integral += width*(sum(y[i]/(i+1) for i in range(DEG+1))+arb(0, tail))
    edge = arb(-64).exp()/32
    K = (arb(".4")/(integral+arb(0, edge))).sqrt()
    require(K < 1.25, "input")
    return K


def linear():
    delta = 2*(arb(".06")/arb(8).sqrt()).asin()
    require(2*delta < arb.pi(), "unwrap")
    counts = []
    for arc in (2*arb.pi(), arb.pi()/8):
        n = int(float(arc/delta))+1
        require((n-1)*delta < arc and arc < n*delta, "exact linear counts")
        counts.append(n)
    return counts


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def local(width, g, diag, off):
    """Two columns about the left endpoint in coordinates x_left + width*t."""
    d = width*diag
    f = [width*off*g[j] for j in range(DEG)]
    a, b, c, e = [ONE], [ZERO], [ZERO], [ONE]
    for k in range(DEG):
        aa = bb = cc = ee = ZERO
        for j in range(k+1):
            t = f[k-j]
            aa += t*c[j]
            bb += t*e[j]
            cc += t*a[j]
            ee += t*b[j]
        a.append(aa/(k+1))
        b.append(bb/(k+1))
        c.append((cc+d*c[k])/(k+1))
        e.append((ee+d*e[k])/(k+1))
    tail = noise((5*width*7).exp()/(4*5**DEG))
    return tuple(sum(row)+tail for row in (a, b, c, e))


def bump(diag, off):
    # On the omitted 1/32, compare with free propagation by Duhamel.
    loss = noise(abs(off)*arb(-64).exp()*(arb(7)/32).exp()/32)
    y = (ONE+loss, loss, loss, (diag/32).exp()+loss)
    for width, g in panels():
        y = multiply(local(width, g, diag, off), y)
    return multiply((y[0], y[2], y[1], y[3]), y)


def transfer(z):
    diag = -z.sin()
    off = acb(0, -normalize())*(z/2).cos()
    require(abs(diag)+abs(off) < 7, "complex spatial disk")
    c, o = bump(diag, off), bump(diag, off/2)
    gap = (4*diag).exp()
    return (o[0]**2*c[0]+o[1]*o[2]*c[3]*gap**2,
            o[0]*gap*(o[1]*c[2]+o[2]*c[1]))


def halfplane(values):
    for k in range(4):
        if all((z.real, z.imag, -z.real, -z.imag)[k] > 0 for z in values):
            return k
    raise ArithmeticError("no open half-plane")


def axis(index):
    require(0 <= index < AXES, "axis panel")
    width = arb("4.5")/(6*AXES)
    data = [transfer(acb(0, (width*(6*index+j)).asinh())) for j in range(7)]
    return [list(map(text, v)) for v in data]


def newton(values):
    out = [values[0]]
    for j in range(1, len(values)):
        values = [(b-a)/j for a, b in zip(values, values[1:])]
        out.append(values[0])
    return out


def segment(data, steps=48):
    # Divided differences at nodes 0,...,6 for both extremes of the cosine.
    poly = [newton([acb(*a)+y*acb(*b) for a, b in data]) for y in (YLO, YHI)]
    radius = arb(".18")
    rem = (38*radius).exp()*720*(arb("4.5")/(6*AXES*radius))**7
    require(rem < arb(".004"), "interpolation")
    def enclose(x):
        values = []
        for p in poly:
            acc = p[6]
            for j in range(5, -1, -1):
                acc = p[j]+(x-j)*acc
            values.append(acc+noise(rem))
        return values
    stride = arb(6)/steps
    word = []
    for i in range(steps):
        k = halfplane(enclose(i*stride+arb(stride/2, stride/2)))
        if not word or word[-1] != k:
            word.append(k)
    return word, enclose(0), enclose(6)


def winding(data):
    require(len(data) == AXES, "coverage")
    word = []
    for i, block in enumerate(data):
        if i:
            for a, b in zip(data[i-1][-1], block[0], strict=True):
                require(acb(*a).overlaps(acb(*b)), "axis seam")
        part, start, end = segment(block)
        if not i:
            require(all(z.imag.contains(0) for z in start), "axis origin")
        word.extend(part)
    require(all(v.real > 0 for v in end) and arb("4.5").asinh() > arb("2.2"), "closure")
    # Positive contour goes down the axis, then follows a right half-plane arc.
    path = [0]+word[::-1]+[(-s) % 4 for s in word]+[0]
    turns = [(j-i+1) % 4-1 for i, j in zip(path, path[1:])]
    require(2 not in turns and sum(turns) % 4 == 0, "angle lift")
    return sum(turns)//4


def direction(j):
    return (acb(0, 2*arb.pi()*j/DFT)).exp()


def disk(j):
    return [text(t) for t in transfer(ORIGIN+R*direction(j))]


def coefficients(data):
    require(len(data) == DFT, "circle coverage")
    err = noise(arb(2)/(4**DFT-1))
    return [[sum(acb(*v[k])*direction(-j*m) for j, v in enumerate(data))/DFT+err
             for m in range(ORDER)] for k in (0, 1)]


def jet(p, w):
    f = p[-1]
    d = ZERO
    for v in reversed(p[:-1]):
        d, f = d*w+f, f*w+v
    s = abs(w).abs_upper()/4
    require(s < arb(".12"), "Taylor working disk")
    return (f+noise(2*s**ORDER/(1-s)),
            d+noise(s**(ORDER-1)*(ORDER/(1-s)+s/(1-s)**2)/2))


def contraction(offset, residual, radius):
    require(abs(residual) < 1, "contraction")
    z = offset+residual*noise(radius)
    require(abs(z.real) < radius and abs(z.imag) < radius, "interior")
    return z


def isolate(pair, y, radius):
    def value(w, param):
        (a, da), (b, db) = [jet(p, w) for p in pair]
        return a+param*b, da+param*db, b

    # Newton supplies guesses only. The interval test starts at the last midpoint.
    centre = ZERO
    for _ in range(7):
        f, d, _ = value(centre, y.mid())
        centre = (centre-f/d).mid()
    inv = (1/value(centre, y.mid())[1]).mid()
    f = value(centre, y)[0]
    _, d, b = value(centre+noise(radius), y)
    image = contraction(-inv*f, 1-inv*d, radius)
    z = ORIGIN+R*(centre+image)
    slope = (R*b/d).imag
    require(arb(".19") < z.real < arb(".30") and arb(".045") < z.imag < arb(".105"), "box")
    require(slope > 0, "speed orientation")
    return dict(root=text(z), speed=z.imag.tanh().str(24), charge=(4*z.real).str(24),
                minus_dh_dy=slope.str(20), contraction=abs(1-inv*d).str(14))


def branch(data):
    pair = coefficients(data)
    step = (YHI-YLO)/PANELS
    rows = [isolate(pair, YLO+i*step+arb(step/2, step/2), arb(".015")) for i in range(PANELS)]
    endpoints = {}
    for j in (13, 14, 15):
        y = (arb.pi()*j/16).cos()
        require(YLO < y < YHI, "phase enclosure")
        endpoints[str(j)] = isolate(pair, y, arb("1e-8"))
    return rows, endpoints
