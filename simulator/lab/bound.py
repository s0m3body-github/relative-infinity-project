"""Portable checks on raw bound-clock histories. No eigensolver or worker imports."""
from fractions import Fraction
from math import atan2, ceil, cos, isclose, isqrt, pi, sin, sqrt
from .binding import _clock


def require(condition, label):
    if not condition:
        raise ValueError(label)


def interval(data, earlier):
    rows = data["results"]
    signed = {k[:-3]: _clock(rows, k[:-3]) for k in rows if k.endswith("-99")}
    require(len(signed) == 9 and earlier["audit"]["flags"] == ["bare", "half"], "lost grid")
    for n in (24, 48):
        residual = sum(signed[f"{s}-{n}-128"] for s in ("lapse", "strain"))
        residual -= _clock(earlier["results"], f"bare-{n}")
        require(abs(residual) < 1e-6, "conformal closure")
    for s, target in (("lapse", .173535), ("strain", 0.)):
        require(abs(signed[s+"-48-128"]-target) < .0001 and
                abs(signed[s+"-24-128"]-signed[s+"-24-256"]) < 2e-6, "volume or strain")
    require(signed["frozen-48-128"] < -.0001, "lost adverse strain")
    return dict(doublets=14*len(signed), signed=signed)


def beat(data):
    rows = data["results"]
    ref = rows["stationary"]["levels"][0]
    require(abs(ref["period"]-8775.220338) < .0001 and
            abs(ref["visibility"]-.999963139189) < 1e-10, "continuum clock")
    for label, row in rows.items():
        if label.startswith("trace-") or label == "unmixed":
            require(len(row["times"]) == 33 and len(row["channels"]) == 4, "incomplete evolution")
            for t, *block in zip(row["times"], *row["channels"], strict=True):
                for i, p in enumerate(block):
                    phase = row["gap"]*t-i*pi/2
                    require(abs(p-(1+row["visibility"]*cos(phase))/2) < 1e-9, "channel")
                    if label == "trace-256-8":
                        target = (1+ref["visibility"]*cos(ref["gap"]*t-i*pi/2))/2
                        require(abs(p-target) < .002, "continuum drift")
                require(abs(sum(block)-2) < 1e-9, "phase average")
            require(max(row["energy"], row["norm"]) < 1e-9 and row["residual"] < 1e-8,
                    "free budget")
        if not label.startswith("read-"):
            continue
        require(set(row["trials"]) == {"coherent", "pulse4", "pulse40"}, "pulse selection")
        require(max(row["balance"], row["norm"]) < 1e-8, "switch work")
        for bias in row["preparation"].values():
            require(min(bias["bound"]) > .48 and bias["leakage"] < .001, "pulse leakage")
        for trial in row["trials"].values():
            stored = trial["stored"]
            require(len(stored) == len(trial["before"]) == 8, "incomplete receiver")
            contrast = max(stored)-min(stored)
            for x, y in zip(trial["before"], stored):
                expected = sin(row["area"])**2*(1 if row["identity"] else x)
                require(abs(y-expected) < .005, "changed read")
            if row["identity"] or not row["area"]:
                require(contrast < 1e-9, "inactive receiver")
            elif row["area"] == pi/2:
                require(contrast > .98 and abs(sum(stored)/8-.5) < .001, "contrast")
    full = rows["read-256-4-full"]["trials"]["coherent"]
    require(max(full["infidelity"]) > .49, "lost backreaction")
    return dict(period=ref["period"], minimum=ref["minimum"], disturbance=max(full["infidelity"]))


def acceleration(sample):
    x, p, m, q, r = sample["x"]
    return (4*(p+m-2*x)/64**2-(q+r-2*x)/128**2)/3


def fall(data):
    rows = data["results"]
    for row in (r for k, r in rows.items() if k.startswith("ramp-")):
        for i, samples in enumerate(row["samples"]):
            quiet, forward, reverse = map(acceleration, samples)
            alpha = (reverse-forward)/(2*row["gradient"])
            require(forward < quiet < reverse and abs(alpha-row["alpha"][i]) < 1e-10,
                    "changed centroid motion")
            require(max(max(r["drift"], r["norm"]) for r in samples) < 1e-8, "lost energy")
    result = {}
    for exp in (2, 3, 4):
        rates = []
        for v in (0, 1, 2):
            row = rows[f"hold-{exp}-{v}"]
            zero, p, m, q, r = row["phase"]
            R = (4*(q-r)/.002-(p-m)/.004)/(3*zero)
            rates.append(R)
            require(abs(R-row["R"]) < 1e-5 and abs(R-v+1) < .0001, "clock response")
            if v == 1:
                continue
            a, b = rows[f"ramp-{exp}-{v}-128-512"]["alpha"]
            low, high = row["alpha"]
            require(max(abs(a-low), abs(b-high)) < .0002, "fall")
            require(isclose(row["minus_work"], row["gap_change"], rel_tol=1e-5), "support work")
            if v == 0:
                require(abs((b-a)/(high-low)-1) < .02, "differential sign or magnitude")
                product = 4*row["time"]*abs(high-low)
                require(abs(product-4*pi/.98) < .001, "limiting cost")
        require(abs(rates[0]+rates[2]-2*rates[1]) < 1e-5, "conversion interpolation")
        result[str(exp)] = dict(rates=rates, product=product)
    return dict(plateaus=result)


def fractions(m, a, b=.8):
    """Additional zero-transfer diagnostic from the closed continuum pole."""
    s = m*m
    v = a*a+b*b-s
    det = 4*a*a*b*b-v*v
    ell = 2*atan2(sqrt(det), v)/sqrt(det)
    slope = (2-v*ell)/det
    def density(x, y):
        return ((s+y*y-x*x)*ell+(s+x*x-y*y)/(x*x))/(2*s*det*slope)
    x, y = density(a, b), density(b, a)
    contact = -ell/(s*slope)
    require(abs(2*(a*a*x+b*b*y)+contact-1) < 1e-10, "missing binding contribution")
    return [x, y, contact]


def atan_bounds(x):
    """Consecutive even and odd partial sums for 0 <= x < 1."""
    require(0 <= x < 1, "arctangent argument")
    lower = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(32))
    return lower, lower+x**65/65


def pole_bounds(a, b, mass):
    """Bound 4 pi Pi at an exact rational mass on the v < 0 branch."""
    t = mass**2-a*a-b*b
    det = 4*a*a*b*b-t*t
    require(t > 0 and det > 0, "wrong pole branch")
    scale = 10**20
    n = isqrt(det.numerator*scale**2//det.denominator)
    lo, hi = Fraction(n, scale), Fraction(n+1, scale)
    p, q = atan_bounds(Fraction(1, 5))
    r, s = atan_bounds(Fraction(1, 239))
    lower = 2*(16*p-4*s-atan_bounds(hi/t)[1])/hi
    upper = 2*(16*q-4*r-atan_bounds(lo/t)[0])/lo
    return Fraction(int(scale*lower), scale), Fraction(ceil(scale*upper), scale)


def composition(masses):
    """Exact post-study check. The floating estimates only suggest trial brackets."""
    a0, b = Fraction(1, 5), Fraction(4, 5)
    ref = pole_bounds(a0, b, Fraction(49, 50))
    ratios = []
    for i, mass in enumerate(masses):
        a = a0 if i < 2 else Fraction(7, 20)
        mix = Fraction(99 if i % 2 else 101, 100)
        m = Fraction(str(mass))
        low, high = m-Fraction(1, 10**10), m+Fraction(1, 10**10)
        lower = pole_bounds(a, b, low)
        upper = pole_bounds(a, b, high)
        require(mix*lower[1] < ref[0] and mix*upper[0] > ref[1], "unbracketed mass")
        # L and S increase together. Bound numerator and denominator separately.
        def pieces(x, y, s, ell):
            numerator = (s+y*y-x*x)*ell+(s+x*x-y*y)/(x*x)
            denominator = 2*s*(2+(s-x*x-y*y)*ell)
            require(s > x*x+y*y and numerator > 0 and denominator > 0, "density domain")
            return numerator, denominator
        values = []
        for x, y in ((a, b), (b, a)):
            u, v = pieces(x, y, low**2, lower[0])
            w, z = pieces(x, y, high**2, upper[1])
            values.append(u/z if i < 2 else w/v)
        ratios.append(values)
    return [ceil(10**6*max(ratios[i+2][j]/ratios[i][j] for j in (0, 1))) for i in (0, 1)]


def source(data):
    rows = data["results"]
    pair = rows["pair"]
    require(pair["K0"] > 0 and pair["below"] > 0 > pair["above"], "charged pole")
    for size in (1, 2):
        scan = rows[f"scan-{size}"]
        require(min(scan["floor"]) > .5 and 0 < scan["margins"]["pole"] < .4,
                "neutral inverse or pole")
        for key, limit, tolerance in (("candidate", 1., 1e-4), ("control", 4., .001)):
            a, b = scan[key]["V"][-2:]
            for i, row in enumerate(b):
                for j, x in enumerate(row):
                    require(x < 0 and abs(x/a[i][j]-limit) < tolerance, "exchange range")
        tuned = scan["tuned"]
        residue = [x for row in tuned["residue"] for x in row]
        spread = 1-min(residue)/max(residue)
        require(abs(spread-tuned["spread"]) < 1e-10 and spread > .01 and tuned["beyond"] < 0,
                "lost universality or stability failure")
        for key, sample in rows.items():
            if not key.startswith(f"static-{size}-"):
                continue
            for i, row in enumerate(sample["energy"][0]):
                for j, x in enumerate(row):
                    require(x < 0 and abs(sample["energy"][-1][i][j]/x) < .01, "range")
                    for left, right in zip(sample["left"], sample["right"], strict=True):
                        require(abs(left[i][j]+right[i][j]) < 1e-10, "reaction")
    # Contrast two charged species at fixed neutral label. Nonnegative common
    # weights give a weighted average of the two ratios of normalized densities.
    terms = [fractions(m, a) for m, a in zip(scan["masses"], (.2, .2, .35, .35), strict=True)]
    ceilings = [max(terms[i+2][j]/terms[i][j] for j in (0, 1)) for i in (0, 1)]
    require(max(ceilings) < 1 and all(min(x, y) > 0 > z for x, y, z in terms),
            "recheck the density-only obstruction")
    bounds = composition(scan["masses"])
    require(max(bounds) < 846000, "density obstruction")
    return dict(composition_ceiling=max(ceilings), by_branch=ceilings, terms=terms,
                upper_millionths=bounds,
                critical_spread=spread)
