"""Portable reconstruction from tensor components and signed ring spectra."""
from decimal import Decimal as D, localcontext
from math import atan, pi, sqrt

from .binding import _signed
from .transverse import check, close

TAGS = ("left", "mid", "right")


def field(m, point):
    """Use the component normalization, self subtraction and the two distinct limits."""
    z, raw, ref = point["z"], point["reading"], point["reference"]
    beta = m*(1-m)
    nu = (4-beta*z*z)/(2*z)
    close(nu, ref["nu"], "nu")
    h, f = [], []
    for c in (m, 1-m):
        t = (c*z/2)**2
        h.append(c*(sum((-t)**i/(2*i+3) for i in range(10)) if t < .01
                    else (1-atan(sqrt(t))/sqrt(t))/t))
        f.append(1/(1+t))
    own = -pi*z*sum(t*t for t in f)/16
    close(raw["selfL"], 0, "self L", 1e-10)
    close(raw["selfT"], own, "self T", 1e-10)
    close(raw["matterL"], sum(h), "matter L")
    close(raw["matterT"], (m*f[0]+(1-m)*f[1]-sum(h))/2, "matter T")
    balance = raw["matterL"]+raw["selfL"]+raw["crossL"]
    close(balance, raw["balance"], "balance", 1e-12)
    close(balance, 0, "longitudinal", 1e-9)
    scale = 4/(beta*z*z)
    photon = scale*(raw["crossL"]-raw["crossT"]+raw["selfL"]-raw["selfT"])
    total = photon+scale*(raw["matterL"]-raw["matterT"])
    close(photon, raw["photon"], "photon")
    close(total, raw["total"], "total")
    close(total+scale*own, raw["noSelf"], "omit finite self")
    g = (1/3-nu**2/5+nu**4/7 if abs(nu) < .001 else (1-atan(nu)/nu)/nu**2)
    base = -scale*(own+1.5*sum(h))
    one, two = (base+scale*k*g/z for k in (nu, 1))
    close(one, photon, "one inverse", 1e-6)
    close(one, ref["photon"], "analytic photon")
    close(two, ref["printedPhoton"], "printed photon")
    close(total, ref["total"], "total analytic", 1e-6)
    close(total+two-one, ref["printed"], "printed total", 1e-6)
    if z < 4:
        close(total, point["trace"], "prior trace", 1e-6)
    return abs(photon-ref["photon"]), abs(total-ref["total"])


def coulomb(rows, audit):
    for order in (96, 192, 384):
        errors = []
        for j in (1, 2, 3, 5, 7, 8, 9):
            m = j/10
            beta = m*(1-m)
            zero = 2/sqrt(beta)
            series = rows[f"field-{j}-{order}"]
            close(m, series["m"], "mass fraction")
            check(series["order"] == order, "integration order")
            expected = (.05, .25, .5, 1, 1.5, 2, 3.5, 8, 12, 4/(1+sqrt(1+4*beta)),
                        zero*(1-1e-5), zero, zero*(1+1e-5))
            for i, (z, point) in enumerate(zip(expected, series["points"], strict=True)):
                close(z, point["z"], "transfer", 1e-12)
                errors.append(field(m, point))
                if order == 384:
                    for k in ("total", "photon"):
                        value = point["reading"][k]
                        for index, tol in ((f"{10-j}-384", 1e-6), (f"{j}-192", 1e-5)):
                            close(value, rows["field-"+index]["points"][i]["reading"][k],
                                  "mass exchange or refinement", tol)
            limit = rows["limits"]["masses"][str(j)]
            close(limit["xi"], 1/(4*beta), "point matching")
            last = limit["series"][-1]
            close(last["photon"], (4/beta-2)/5, "photon moment", 1e-5)
            close(last["total"], 1/beta-1, "forward", 1e-5)
            for k, target in (("printed", -2.), ("slope", -pi/8), ("noSelf", -pi/2)):
                close(last[k], target, k, 1e-5)
        for k, column in zip(("photon", "total"), zip(*errors)):
            close(max(column), audit["grids"][str(order)][k], "projection audit", 1e-11)
    sample = rows["field-5-384"]["points"][1]
    check(sample["reference"]["printed"] < -89 < sample["reading"]["noSelf"] < 0
          and sample["reading"]["total"] > 2.62, "equal-mass counterexample")
    return len(errors)


def bracket(cert):
    """Independent decimal Newton poles and half-angle integrals. No interval claim here."""
    with localcontext() as ctx:
        ctx.prec = 48
        a, b = D(".2"), D(".8")
        circle = D("3.1415926535897932384626433832795028841971693993751")

        def loop(s):
            t = s-a*a-b*b
            det = (2*a*b-t)*(2*a*b+t)
            x = ((2*a*b-t)/(2*a*b+t)).sqrt()
            angle = 2*x*sum((-x*x)**j/(2*j+1) for j in range(60))
            p = 2*(circle-angle)/det.sqrt()
            return p, (2+t*p)/det, det

        rest = D(".98")**2
        states = []
        for factor in (D("1.01"), D(".99")):
            target = loop(rest)[0]/factor
            s = rest
            for _ in range(8):
                p, norm, _ = loop(s)
                s += (target-p)/norm
            p, norm, det = loop(s)
            check(abs(p-target) < D("1e-40"), "decimal pole")
            states.append((s, p, norm, det))

        def difference(q):
            shifts = []
            for s, p, norm, det in states:
                value = -p
                for m, n in ((a, b), (b, a)):
                    x = q/2
                    r = (x*x+m*m).sqrt()
                    edge = ((r+x)/m).ln()/(r*x)
                    top = (s+n*n-m*m)*p+(s+m*m-n*n+q*q/2)*edge
                    value += r*r*top/(det+n*n*q*q)
                shifts.append(value/(norm*(s+q*q/4).sqrt()))
            check(min(shifts) > 0, "level signs")
            return shifts[1]-shifts[0]

        lo, hi, scale = (cert[k] for k in ("lo", "hi", "denominator"))
        check(hi-lo == 1 and scale == 10**14 and cert["bits"] == 192, "root width")
        check(difference(D(lo)/scale) > 0 > difference(D(hi)/scale), "interval signs")
        close(cert["mid"], (lo+hi)/(2*scale), "midpoint", 1e-16)
        return cert["mid"]


def spectrum(rows, prefix, q, sample, steps):
    upper, lower = [rows[prefix+suffix] for suffix in ("-99", "-101")]
    for item in (upper, lower):
        close(q, item["q"], "transfer", 1e-14)
        check(_signed(item, False, steps) > 0, "individual energy shift")
    gap = sum(upper["flat"][k]-lower["flat"][k] for k in ("even", "odd"))/2
    close(gap, sample["gap"], "moving gap", 1e-12)
    check(gap > 0, "level order")
    fine, coarse = [(upper[k]-lower[k])/gap for k in ("fine", "coarse")]
    close(fine, sample["slope"], "interval", 1e-9)
    close(abs(fine-coarse), sample["field"], "extrapolation", 1e-9)
    return fine


def verify(data, earlier):
    rows, audit = data["results"], data["audit"]
    count = coulomb(rows, audit)
    root = bracket(rows["continuum"]["bracket"])
    points = rows["continuum"]["points"]
    for tag, pair in points.items():
        closed = pair["closed"]
        for trial in pair.values():
            a, b = trial["energies"]
            u, v = trial["shifts"]
            close((v-u)/(b-a), trial["beat"], "continuum splitting")
            close(trial["beat"], closed["beat"], "triangle quadrature", 1e-7)
            close(u/a, trial["levels"][0], "lower level")
            close(v/b, trial["levels"][1], "upper level")
    for law in ("bare", "half"):
        close(points[law+"0"]["closed"]["beat"], 1., "forward interval")
        old = earlier["audit"]["intervals"][law]["fine"]["fine"]
        close(old-points[law]["closed"]["beat"], audit["old"][law], "earlier pitch")
    ring = audit["ring"]
    for tag, factor in zip(TAGS, (.9, 1., 1.1)):
        target = points[tag]["closed"]
        close(root*factor, target["q"], "zero transfer grid", 1e-14)
        close(target["beat"], ring[tag]["target"], "continuum target")
        for grid in ("32-4", "64-4", "96-4", "64-8"):
            sample = ring[tag]["values"][grid]
            slope = spectrum(rows, tag+"-"+grid, target["q"], sample, (.002, .001, .0005))
            if grid == "96-4":
                close(slope, ring[tag]["slope"], "fine grid")
                close(slope-target["beat"], ring[tag]["error"], "initial error")
                check((abs(ring[tag]["error"]) >= .01) == (tag == "left"), "original miss")
    check(ring["left"]["slope"] > 0 > ring["right"]["slope"], "flank signs")
    return dict(points=count, zero=root, miss=ring["left"]["error"], doublets=168)


def refine(data, first):
    check(first["flags"] == {"review": ["pitch-left"]}, "missing adverse control")
    rows = data["results"]
    worst, derivative = 0., 0.
    for tag in TAGS:
        ref = first["audit"]["ring"][tag]
        q = first["results"]["continuum"]["points"][tag]["closed"]["q"]
        result = data["audit"]["comparison"][tag]
        for grid, trial in rows[tag]["grids"].items():
            close(q, trial["q"], "cyclic transfer", 1e-14)
            a, b = trial["probes"]
            u, v = sqrt(a["pole_E2"]), sqrt(b["pole_E2"])
            close(v-u, trial["gap"], "cyclic gap", 1e-12)
            for k in ("bare", "half"):
                close((v*b[k]-u*a[k])/(v-u), trial[k], "finite derivative")
            bias = trial["half"]-ref["target"]
            close(bias, result["residuals"][grid], "bias")
            if grid == "1536-4":
                derivative = max(derivative, abs(bias))
            if grid in ref["values"]:
                old = result["previous"][grid]
                close(old["remainder"], ref["values"][grid]["slope"]-trial["half"], "old field")
                close(old["regulator"], bias, "old pitch")
        for n in ("96", "144"):
            sample = result["updated"][n]
            value = spectrum(rows, tag+"-"+n, q, sample, (.00025, .000125, .0000625))
            grid = rows[tag]["grids"][n+"-4"]
            close(grid["gap"], sample["gap"], "fixed calibration", 1e-10)
            close(value, grid["half"], "field limit", 1e-5)
            close(value-grid["half"], sample["remainder"], "new field")
            close(value-ref["target"], sample["error"], "new pitch")
            if n == "144":
                worst = max(worst, abs(value-ref["target"]))
            if tag != "mid":
                check((value > 0) == (tag == "left"), "sign reversal")
    check(worst < .01 and derivative < .0001, "refinement")
    return dict(worst=worst, derivative=derivative, doublets=84)
