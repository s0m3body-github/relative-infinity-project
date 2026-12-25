"""Finite witness pairs for an input ambiguity independent of the chosen inverse."""
import math
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import inference, reveal, stream, vector

PAIRS = {"joint": ((.28, .36), (.30, .36*(.28/.30)**1.5)),
         "law": ((.26, .26), (.26, .272)),
         "state": ((.26, .19), (.268, .19))}
RECIPE = "observability-ambiguity-run"
ANGLE = .115


def relation(values, allowances, eps):
    v = np.abs(values)
    if np.max(v+allowances) <= 2*eps:
        return "overlap"
    if np.max(v-allowances) > 2*eps:
        return "disjoint"
    return "open"


def trace(p, lam, method, n):
    if method == "char":
        # Centre characteristics cannot intersect the periodic seam.
        z, _ = stream.prepare(0, 0, n, 1)
        ar, br = np.cos(ANGLE), np.sin(ANGLE)
        u, v = z[:, 0].copy(), z[:, 1].copy()
        a, b = ar*u+br*v, ar*v-br*u
        c = reveal.copies(p, 1)[0]
        z[:, 0], z[:, 1] = (1-c)*a, (1-c)*b
        z[:, 2], z[:, 3] = c*a, c*b
        taps = []
        for i in range(3):
            if i:
                stream.evolve(z, np.ones(2*n), n, n//1024, 0, lam)
            A, B, C, D = z[n]
            taps.append((A+C)/(B+D))
    else:
        x = np.arange(-32*n, 32*n)/n
        k = 2*np.pi*np.fft.fftfreq(len(x), 1/n)
        w = np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
        cs, sn = np.cos(ANGLE), np.sin(ANGLE)
        ports = np.stack((cs*w+sn*w.conj(), cs*w.conj()-sn*w))
        z = ports[:, None, :]*vector.mix(p)[None, :, None]
        sub = n//32
        dt = 1/(1024*sub)
        def rhs(z):
            return vector.rhs(z, k, 1., lam)
        taps = []
        for i in range(3):
            if i:
                for _ in range(sub):
                    a = rhs(z)
                    b = rhs(z+dt*a/2)
                    c = rhs(z+dt*b/2)
                    d = rhs(z+dt*c)
                    z += dt/6*(a+2*b+2*c+d)
            A, B = z[:, :, 32*n].sum(axis=1)
            taps.append(A/B)
    return np.log(np.array(taps[1:])/taps[0])


def probe(p, lam, method, n):
    z = trace(p, lam, method, n)-trace(0., lam, method, n)
    return np.stack((z.real, z.imag), axis=1).ravel().tolist()


def trial(key):
    pair, which, method = key.split("_")
    p, lam = PAIRS[pair][int(which)]
    if method == "char":
        copies = reveal.copies(p, 1)
        pos = [[float(reveal.integrate(c, lam, n)[0]) for c in copies] for n in (256, 512, 1024)]
        grids = (2048, 4096)
    else:
        arms = inference.arms(p, math.sqrt(p*(1-p)))
        pos = [[float(inference.predict(q, h, lam, n)[0]) for q, h in arms] for n in (32, 64)]
        grids = (64, 128)
    return dict(p=p, lam=lam, X=pos, Z=[probe(p, lam, method, n) for n in grids])


def score(pair, rows):
    def get(i, method, key):
        return np.array(rows[f"{pair}_{i}_{method}"][key])
    out = {}
    for key, floor, names in (("X", 2e-10, ("A", "B")), ("Z", 2e-12, ("coarse", "fine"))):
        ch, fo = [get(1, method, key)-get(0, method, key) for method in ("char", "fourier")]
        v = ch[-1]
        u = 4*np.max(np.abs(np.stack((ch[-2], *fo))-v), axis=0)+floor
        item = dict(difference=v.tolist(), allowance=u.tolist(),
                    min_half=(np.maximum(abs(v)-u, 0.)/2).tolist(),
                    max_half=((abs(v)+u)/2).tolist())
        if key == "Z":
            item["midpoint"] = ((get(0, "char", key)[-1]+get(1, "char", key)[-1])/2).tolist()
            for name, eps in zip(names, (1e-6, 1e-9)):
                item[name] = relation(v, u, eps)
        else:
            for i, name in enumerate(names):
                a, b = abs(np.diff(ch[:, i]))
                item[name] = relation(v[i], u[i], 2e-6) if reveal.converging(a, b) else "open"
        out[key] = item
    out["witness"] = out["Z"]["coarse"] == "overlap" and out["X"]["B"] == "disjoint"
    return out


if __name__ == "__main__":
    if len(sys.argv) > 1:
        evidence("reading", trial(sys.argv[1]))
        verdict("diagnostic")
    else:
        packets, inputs = parents(RECIPE)
        rows = {p["part"]:files["reading.json"] for p, files in packets}
        panels = {key:score(key, rows) for key in PAIRS}
        flags = [key for key, panel in panels.items()
                 if not panel["witness"] or panel["Z"]["fine"] != "disjoint"]
        tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_"+k for k in ("ambiguity", "reveal", "inference", "stream", "vector")]))
        if not tests.wasSuccessful():
            flags.append("tests")
        sources = {f:sha(stream.AREA/f) for f in ("ambiguity.py", "test_ambiguity.py",
            "public_ambiguity_push.json", "ambiguity-forecast.md", "reveal.py", "inference.py",
            "stream.py", "vector.py")}
        evidence("summary", dict(panels=panels, inputs=inputs, rows=rows, sources=sources,
                                 flags=flags, tests=tests.testsRun))
        verdict("gap" if flags else "diagnostic")
