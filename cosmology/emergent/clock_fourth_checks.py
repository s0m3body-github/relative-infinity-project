"""Cross-checks separate from the analytic sign enclosures."""
import math
from pathlib import Path
import json

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from flint import arb
from . import clock_fourth as f

HERE = Path(__file__).parent


def integral(a):
    # Evaluate the real integral before the polylogarithm expansion.
    s, w = math.sin(a), math.cos(a)
    K = -(math.pi**2/3-a*a)/(8*s*s)-a/(4*s*w)

    def integrand(y):
        t = math.exp(-y)
        x = t*(2*w+t)
        # log1p(x)/x - 1 without loss of the exponentially small remainder
        rem = (math.log1p(x)/x-1 if x > .001 else
               sum((-x)**j/(j+1) for j in range(1, 7)))
        tail = 2*y*t+t+(2*w+t)*(x+(1+x)*rem)
        p = 2*s*s+2*y+w*w*y*y
        q = 2*w+4*w*y
        return 2*w*w*y*t*(y*y-8*s*s*K)+p*tail+q*t*(tail+2*w*(1+y))

    val, error = quad(integrand, 0, 88, epsabs=1e-11, epsrel=2e-13)
    scale = 64*s**6*w
    return -val/scale, error/scale


def comparisons():
    result = dict(flags=[], single={}, pairs={})
    for x in (".4", ".5", ".6", ".85", "1", "1.29877495384", "1.30", "1.5"):
        val, error = integral(float(x))
        T = float(f.temporal(arb(x)))
        result["single"][x] = dict(T=T, integral=val, quad_error=error, difference=T-val)
        if not abs(T-val) < 1e-10*max(1, abs(T)):
            result["flags"].append("log integral "+x)
    from . import moment_response as m
    for name, angles in m.PAIRS.items():
        a, b = [arb(str(x)) for x in angles]
        analytic = np.array([[1., float(f.tidal(x)), -float(f.tidal(x)), float(f.temporal(x)),
                              -float(f.temporal(x)+f.spatial(x)), float(f.spatial(x))] for x in (a, b)])
        for length, order in ((192, 96), (384, 144), (384, 208)):
            row = m.spectrum(name, length, order, .001)
            diff = (np.array(row["individual"])-analytic)
            key = f"{name}-{length}-{order}"
            result["pairs"][key] = dict(differences=diff.tolist(), worst=float(abs(diff).max()))
            if not abs(diff).max() < 2e-7:
                result["flags"].append(key)
    return result


def stationary():
    from . import moment_response as m
    from flint import acb
    reports = json.loads((HERE/"moment_tangent_results.json").read_bytes())["pairs"]
    root = brentq(lambda k: m.form(.85, k)-m.form(.60, k), .5, .6, xtol=1.e-15)
    out = dict(root=root, common=m.form(.60, root), profiles={}, flags=[])
    if not (abs(root-.570295894583584) < 2e-14 and abs(out["common"]-1.232110536964) < 1e-12):
        out["flags"].append("crossing")
    for x in (".6", ".85", "1.29877495384", "1.30"):
        a = arb(x)
        s, w = a.sin(), a.cos()
        row = out["profiles"][x] = {}
        for label in (".10", ".570295894584", "2"):
            k = arb(label)

            def source(t, analytic):
                u = s/(s*t+acb(0, a/2)).cosh()
                v = s/(s*t-acb(0, a/2)).cosh()
                return 2*(u*u+v*v)*(k*t).cos()

            # Twice the integral over the positive half-line. |cosh| >= exp(s x)/4
            # on the omitted real tail. No complex conjugation inside the integrator.
            cut = 100
            tail = 32*s*(-2*s*cut).exp()
            integral = acb.integral(source, 0, cut)
            z = k/(2*s)
            exact = 2*arb.pi()*k*(a*z).cosh()/(arb.pi()*z).sinh()
            bound = abs(integral-exact)+tail
            row[label] = bound.str(8)
            if not bound < arb("1e-18"):
                out["flags"].append("form factor "+x+" "+label)
    for key, x in (("bareB", ".85"), ("bareC", "1.29877495384")):
        dR = float(f.force(arb(x))-f.force(arb(".6")))
        out[key] = dR-reports[key]["finite64"]
        if not abs(out[key]) < 1e-10:
            out["flags"].append(key)
    return out
