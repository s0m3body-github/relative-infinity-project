"""Check the archived station records and coefficients without the study solver."""
from fractions import Fraction
from math import exp, fsum, isclose, log, pi, prod, sqrt

WEIGHTS = {"one": (1,), "two": (.5, .5), "four": (.25,)*4, "sixteen": (.0625,)*16,
           "unequal": (.75, .25), "near": (31/32, 1/32), "closer": (1023/1024, 1/1024),
           "limit": (), "checks": ()}


def require(ok, label):
    if not ok:
        raise ValueError(f"Radial evidence changed at {label}")


def close(x, y, label, tol=2e-11):
    require(isclose(x, y, rel_tol=0, abs_tol=tol), label)


def scales(clock, ruler, u):
    if clock == "checks":
        f = (1-u/2)**2
    elif clock == "limit":
        f = exp(-u)
    else:
        f = prod((1-u*w/2)/(1+u*w/2) for w in WEIGHTS[clock])
    return f, (1+u/2)**2 if ruler == "harmonic" else 1/f


def distance(clock, ruler, q, r):
    # Independent Simpson quadrature in the recovered coordinate interval.
    if ruler == "inverse":
        return r-1
    step = (r-1)/256
    def integrand(i):
        return prod(scales(clock, ruler, q/(1+i*step)))
    return step/3*fsum([integrand(0), integrand(256)]+[
        (4 if i % 2 else 2)*integrand(i) for i in range(1, 256)])


def stations(clock, ruler, cases):
    settings = [(q, z) for q in (.01, .2, .8, 1.2) for z in (1/64, 1/16)]
    require([(r["q"], r["z"]) for r in cases] == settings, "preparation")
    errors = []
    for row in cases:
        q, z = row["q"], row["z"]
        readings = []
        for s, body in zip((-z, 0, z), row["stations"], strict=True):
            r = body["r"]
            require(r > q/2, "exterior")
            f, h = scales(clock, ruler, q/r)
            close(body["lapse"], f, "redshift")
            close(body["circumference"], 2*pi*r*h, "circumference")
            errors.append(abs(distance(clock, ruler, q, r)-s))
            readings.append(body["circumference"])
        d = (readings[0]+readings[2])/readings[1]-2
        close(d, row["contrast"], "contrast", 1e-15)
        close(d, row["coarse"], "refinement")
        if clock == "checks":
            continue
        if ruler == "inverse":
            lo = (1-z)*exp(q*z/(1-z))+(1+z)*exp(-q*z/(1+z))-2
            hi = q*q*z*z/((1+q/2)*((1-q/2)**2-z*z))
            require(lo-2e-11 <= d <= hi+2e-11 and d > 0, "family bounds")
        if clock == "one" and ruler == "harmonic":
            close(d, 0, "vacuum")
            close(row["ricci"], 0, "radial curvature")
            require(row["equal_r"] > 0, "wrong spacing")
        else:
            require(d > 0 and row["ricci"] < 0, "sign")
    require(max(errors) < 2e-11, "integrated placement")
    return max(errors)


def bending(clock, ruler, ray):
    # Value and slope of the Lagrange interpolant at zero, no linear solver.
    angles = ray["angles"]
    require(len(angles) == 2 and all(len(a) == 8 for a in angles), "ray coverage")
    for a, b in zip(*angles):
        close(a, b, "angular refinement", 1e-13)
    p = sum(w**3 for w in WEIGHTS[clock])
    expected = (4*pi, 48+2*p/3) if ruler == "inverse" else (15*pi/4, (127+p)/3)
    residuals = [[], []]
    require(len(ray["fits"]) == 4, "fit coverage")
    for j, fit in enumerate(ray["fits"]):
        start = 7+j%2
        xs = [2.**(-i) for i in range(start, start+7)]
        terms = []
        for x, angle in zip(xs, angles[j//2][j%2:7+j%2], strict=True):
            others = [y for y in xs if y != x]
            value = (angle-4*x)/x**2*prod(y/(y-x) for y in others)
            terms.append((value, -value*sum(1/y for y in others)))
        for k, tol in enumerate((1e-7, 1e-3)):
            observed = fsum(t[k] for t in terms)
            close(fit[k], observed, "polynomial fit", tol/10)
            if clock != "checks":
                close(observed, expected[k], "bending law", tol)
                residuals[k].append(abs(observed-expected[k]))
    return [max(values, default=0) for values in residuals]


def check_bounds(cert):
    lo, hi = map(Fraction, cert["exponential"])
    require(Fraction(156946848, 10**12) < lo <= hi < Fraction(156946849, 10**12)
            and hi-lo < Fraction(1, 10**55) and Fraction(cert["one"]) == Fraction(10, 56749),
            "rational envelope")
    for m, n in zip(cert["uncertainty"], (10**6, 10**4), strict=True):
        e = Fraction(1, n)
        minimum = (2+lo-2*e)*(1-e)/(1+e)**2-2
        maximum = (2+2*e)*(1+e)/(1-e)**2-2
        close(m["margin"], float(minimum-maximum), "precision")
        require((m["margin"] > 0) == (n == 10**6) and
                m["zero_reachable"] == (n == 10**4), "error overlap")


def verify(data):
    rows = data["results"]
    require(not data["flags"] and rows["tests"]["tests"] == 14, "trial status")
    old = rows["reference"]
    require(old["groups"] == 13 and old["counts"] == {"early": 593, "later": 220}
            and len(old["rows"]) == 12 and old["affine"]["linear_clock"]["min_floor"] > 206,
            "old controls")
    check_bounds(data["audit"]["bounds"])
    beta = {k: old["rows"][k]["beta"] for k in ("one/inverse", "checks/harmonic")}
    require(beta == {"one/inverse": 1., "checks/harmonic": .75}, "material degeneracy control")
    for a, b in zip(rows["ray-one-inverse"]["angles"], rows["ray-checks-harmonic"]["angles"],
                    strict=True):
        for x, y in zip(a, b, strict=True):
            close(x, y, "optical degeneracy", 1e-14)
    views, errors, changes = {}, [], []
    for key in WEIGHTS:
        views[key] = {}
        for ruler in ("inverse", "harmonic"):
            r = rows[f"ray-{key}-{ruler}"]
            s = rows[f"station-{key}-{ruler}"]
            errors.append(stations(key, ruler, s["cases"]))
            changes.append(bending(key, ruler, r))
            if f"{key}/{ruler}" in old["rows"]:
                close(r["impact"], old["rows"][f"{key}/{ruler}"]["impact"], "minimum", 2e-13)
            require(r["outside"] > r["inside"] == r["impact"], "surface cut")
            if ruler == "inverse":
                require(r["critical_u"] < r["throat_u"], "throat")
                for t in r["travel"]:
                    close(t["affine"], 1-1/t["u"], "affine interval")
                    if key == "one":
                        delta = 1/t["u"]-.5
                        dt = .5-delta+2*log(.5/delta)+1/delta-2
                        close(t["time"], dt, "coordinate delay", 1e-7)
            views[key][ruler] = dict(contrast=s["cases"][3]["contrast"], impact=r["impact"],
                                     solar_uas=r["solar"]["au"]["uas"], **s["work"])
    control = views["one"]["harmonic"]
    close(control["impact"], 3*sqrt(3), "control ray")
    close(control["single"], 0, "single surface")
    close(control["double"], -4e-6, "double surface")
    for layers in ("single", "double"):
        close(views["limit"]["inverse"][layers], 0, "universal support")
    same = views["one"]["inverse"]
    close(same["solar_uas"], views["checks"]["harmonic"]["solar_uas"], "optical pair", 1e-7)
    for end, row in data["audit"]["separation"].items():
        a, b = [rows[f"ray-one-{key}"]["solar"][end] for key in ("inverse", "harmonic")]
        close(row["difference"], a["uas"]-b["uas"], "solar difference")
        for width in ("wide", "narrow"):
            close(row[width], a[width][0]-b[width][1], "impact error")
        require(.72 < row["difference"] < .74 and row["wide"] < 0 < row["narrow"], "solar scale")
    return dict(preparations=views, beta=beta, triples=len(errors)*8, max_distance_error=max(errors),
                max_fit_errors=list(map(max, zip(*changes))), separation=data["audit"]["separation"])
