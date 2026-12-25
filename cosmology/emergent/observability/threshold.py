"""Brackets for active identification and work of a spatially restricted probe."""
from itertools import combinations
import math
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import stream, vector

B = math.pi/24
EPS = 1e-6
D = 2*(1-math.cos(.85))
RECIPE = "observability-threshold-run"
PARTS = {f"{mode}{m}" for mode in ("time", "angle") for m in (4, 8, 16)} | {"cost"}


def states(m):
    return [*range(m+1), *range(-1, -m, -1)]


def norm(z):
    return max(abs(z.real), abs(z.imag))


def gap(m):
    return math.sqrt(m-1)/m**2


def current(b):
    return 2*D*math.sin(2*b)


def bracket(m, mode, sign, factor):
    if mode == "time":
        return sign*B, factor*3*EPS/(gap(m)*current(B))
    if mode == "angle":
        t = 1/256
        return sign*factor*.5*math.asin(3*EPS/(2*D*t*gap(m))), t
    raise ValueError(mode)


def initial(x, j, m, b):
    w = np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
    c = vector.mix(abs(j)/m)
    if j < 0:
        c = c.conj()
    r, s = np.cos(b), np.sin(b)
    ports = np.stack([r*w+s*w.conj(), r*w.conj()-s*w])
    return ports[:, None, :]*c[None, :, None]


def ratio(z):
    A, B = z[:, :, z.shape[-1]//2].sum(axis=1)
    return A/B


def stencil(z, n):
    # Independent space-domain right hand side for the vector equations.
    u, v = z
    dx = sum(a*(np.roll(z, -i, axis=-1)-np.roll(z, i, axis=-1))
             for i, a in enumerate((.75, -.15, 1/60), 1))*n
    ju = np.abs(u)**2
    jv = np.abs(v)**2
    J = (ju[1]-jv[1])/3
    a = -dx[0]+1j*(jv.sum(axis=0)*u-v)
    b = dx[1]+1j*(ju.sum(axis=0)*v-u)
    a[1] += 1j*J*u[1]
    b[1] -= 1j*J*v[1]
    return np.stack((a, b))


def readings(m, b, t, n, steps):
    x = np.arange(-32*n, 32*n)/n
    k = 2*np.pi*np.fft.fftfreq(len(x), 1/n)
    dt = t/steps

    def rhs(z):
        return stencil(z, n) if n == 128 else vector.rhs(z, k, 1., 1/3)

    records = {}
    for j in states(m):
        z = initial(x, j, m, b)
        r = ratio(z)
        for _ in range(steps):
            a = rhs(z)
            s = rhs(z+.5*dt*a)
            v = rhs(z+.5*dt*s)
            q = rhs(z+dt*v)
            z += dt/6*(a+2*(s+v)+q)
        records[j] = np.log(ratio(z)/r)
    return {j:z-records[0] for j, z in records.items()}


def evaluate(m, mode, sign, factor):
    b, t = bracket(m, mode, sign, factor)
    sets = [readings(m, b, t, n, k) for n, k in ((32, 2), (64, 4), (128, 8))]
    pairs = []
    for i, j in combinations(states(m), 2):
        a, v, f = (s[i]-s[j] for s in sets)
        allowance = 4*max(norm(a-v), norm(f-v))+2e-12
        pairs.append(dict(i=i, j=j, gap=norm(v), allowance=allowance,
                          low=norm(v)-allowance, high=norm(v)+allowance))
    nearest = min(pairs, key=lambda a:a["gap"])
    lower = min(a["low"] for a in pairs)/2
    upper = min(a["high"] for a in pairs)/2
    floor = min(a["low"] for a in pairs if a["i"] or abs(a["j"]) != 1)
    leading = abs(current(b))*t*gap(m)/3
    result = "resolved" if lower > EPS else "overlap" if upper <= EPS else "open"
    flags = []
    if floor <= 2*upper:
        flags.append("closest")
    if lower < .98*leading or upper > 1.02*leading:
        flags.append("noise")
    if result != ("resolved" if factor > 1 else "overlap"):
        flags.append("bracket")
    history = [{str(j):[z.real, z.imag] for j, z in data.items()} for data in sets]
    return dict(m=m, mode=mode, b=b, t=t, factor=factor, lower=lower, upper=upper, leading=leading,
                nearest=nearest, other_lower=floor, result=result, flags=flags, records=history)


def budget(x, b, p):
    w = np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
    dw = -np.sin(.85)*np.tanh(x*np.sin(.85)-.425j)*w
    F = (w*w).real
    density = 2*np.abs(w)**2
    disturbance = 4*np.sin(.5*b)**2*density
    linear = 2*((w.conj()*dw).imag+F)
    work = (np.cos(2*b)-1)*linear+(1-2*p*p/3)*np.sin(2*b)**2*F**2
    dx = x[1]-x[0]
    return float(np.sum(disturbance)*dx), float(np.sum(work)*dx)


def experiment(n):
    x = np.arange(-32*n, 32*n)/n
    b = B*.5*(1+np.cos(np.pi*np.clip(256*abs(x)-1, 0, 1)))
    out = {}
    for name, angle in (("uniform", B), ("local", b)):
        rows = {}
        for j in states(8):
            z = initial(x, j, 8, angle)
            r = ratio(z)
            q = np.ascontiguousarray(z.transpose(2, 1, 0).reshape(len(x), 4))
            stream.evolve(q, np.ones_like(x), n, n//256, 0, 1/3)
            A, C, E, G = q[len(x)//2]
            log = np.log((A+E)/(C+G)/r)
            if j == 0:
                ref = log
            change, work = budget(x, angle, abs(j)/8)
            rows[j] = dict(Z=[(log-ref).real, (log-ref).imag], change=change, work=work)
        out[name] = rows
    return out


def cost():
    grids = [experiment(n) for n in (2048, 4096)]
    flags, quality = [], {}
    for j in states(8):
        def difference(g):
            return np.subtract(g["local"][j]["Z"], g["uniform"][j]["Z"])
        error = max(float(np.linalg.norm(difference(g))) for g in grids)
        if error > 1e-10:
            flags.append(f"contrast {j}")
        quality[j] = dict(error=error)
        for key in ("work", "change"):
            u, v = [abs(g["local"][j][key]/g["uniform"][j][key]) for g in grids]
            quality[j][key] = v
            quality[j][key+"_upper"] = v+4*abs(u-v)
            if v+4*abs(u-v) >= .1:
                flags.append(f"{key} {j}")
    return dict(flags=flags, grids=grids, quality=quality)


def summarize():
    packets, inputs = parents(RECIPE)
    rows = {p["part"]:files["reading.json"] for p, files in packets}
    if set(rows) != PARTS:
        raise ValueError("Missing threshold case")
    costs = rows.pop("cost")
    brackets = [r for case in rows.values() for r in case]
    flags = [*costs["flags"], *[f for r in brackets for f in r["flags"]]]
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("threshold", "stream", "pulse", "vector")]))
    if not tests.wasSuccessful():
        flags.append("tests")
    stats = {k:max(r[k] for r in costs["quality"].values()) for k in ("error", "work_upper", "change_upper")}
    stats.update(worst_relative=max(abs(r[k]/r["leading"]-1) for r in brackets for k in ("lower", "upper")),
                 resolved=sum(r["result"] == "resolved" for r in brackets),
                 overlap=sum(r["result"] == "overlap" for r in brackets))
    sources = {f:sha(stream.AREA/f) for f in ("threshold.py", "test_threshold.py", "inference-forecast.md",
                    "public_inference_push.json", "stream.py", "vector.py")}
    evidence("summary", dict(sources=sources, inputs=inputs, stats=stats, flags=flags,
                             tests=tests.testsRun, costs=costs, brackets=brackets))
    verdict("gap" if flags else "diagnostic")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        key = sys.argv[1]
        if key == "cost":
            row = cost()
            flags = row["flags"]
        else:
            mode = key.rstrip("0123456789")
            row = [evaluate(int(key[len(mode):]), mode, sign, r)
                   for sign in (-1, 1) for r in (.98, 1.02)]
            flags = [f for case in row for f in case["flags"]]
        evidence("reading", row)
        verdict("gap" if flags else "diagnostic")
    else:
        summarize()
