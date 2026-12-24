"""One distance or projected orbit for GR, prompt emission and the rotating store."""
from collections import Counter
from itertools import product
from math import cos, radians, tau
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import replay

r, s = replay.r, replay.s
b, delay = r.binaries, s.old.b
ROWS = r.archive("status")["results"]["rates"]["rows"]
PARTS = ("tests", "distance", "nominal", "small", "large", "centre", "lower", "upper")
FILES = ("matched.py", "test_matched.py", "matched-protocol.md", "../status.json")
SOURCES = {**replay.SOURCES, **{k: sha(s.HERE/k) for k in FILES},
           "galaxy": sha(delay.HERE/"results"/"galaxy.csv"), "axes": sha(Path(b.__file__))}


def predictions(orbit, scale, reference, tolerance):
    y = {k: scale*replay.rate(orbit, k)[0] for k in replay.KINDS}
    y["standard"] = reference
    wave = [scale*orbit.rate(samples=n) for n in (2048, 8192)]
    error = max(abs(y["direct"]-reference), *(abs(x-y["stored"]) for x in wave))
    if error > tolerance:
        raise ArithmeticError((y, wave))
    return y, dict(wave=wave, max_difference=error, tolerance=tolerance)


def score(y, correction, observed, band, tolerance):
    forecasts = {k: v+correction for k, v in y.items()}
    lo, hi = band
    margin = {k: min(v-lo, hi-v) for k, v in forecasts.items()}
    if min(map(abs, margin.values())) <= tolerance:
        decision = "unresolved"
    else:
        if (margin["standard"] > 0) != (margin["direct"] > 0):
            raise ArithmeticError("prompt disagreement")
        decision = {(True, True): "both", (True, False): "gr_only",
                    (False, True): "stored_only", (False, False): "neither"}[
                        margin["standard"] > 0, margin["stored"] > 0]
    return dict(decision=decision, prediction=forecasts, margin=margin, correction=correction,
                residual={k: v-observed for k, v in forecasts.items()})


def distances():
    row = ROWS["j1757-crossing-delay"]
    point, = row["points"]
    gal = delay.table("galaxy.csv")
    sight = delay.sightline()["markers"]
    ref = delay.radiation_inputs("j1757")["central"]
    y, check = predictions(r.crossing.binary("j1757"), 1.e15, ref, 1.e-5)

    def test(value):
        return score(y, value, point["observed"], row["band"], check["tolerance"])

    markers = {k: dict(kpc=z["kpc"], **test(z["external_fs"])) for k, z in sight.items()}
    if (len(gal) != 401 or any(abs(q[0] - i/20) > 1.e-10 for i, q in enumerate(gal))
            or abs(markers["NE2025"]["prediction"]["stored"]-point["reduced"]) > 1.e-5):
        raise ValueError("changed distance grid or baseline")
    motions = [(-4.46, -2.8), *product((-4.46-.08, -4.46+.08), (-2.8-1.2, -2.8+1.2))]
    scans = []
    for field, mu in product((0, 3, 4), motions):
        points = [dict(kpc=q[0], **test(delay.kinematic(q, field, mu))) for q in gal]
        counts = Counter(p["decision"] for p in points)
        examples = {d: max((p for p in points if p["decision"] == d),
                           key=lambda p: min(map(abs, p["margin"].values()))) for d in counts}
        scans.append(dict(field=field, motion=mu, counts=dict(counts), examples=examples,
                          decisions=[p["decision"] for p in points]))
    return dict(markers=markers, scans=scans, check=check, intrinsic=y,
                observed=point["observed"], band=row["band"])


def axis(target):
    # At fixed first axis, period, tilt and eccentricity, -Pdot scales as x(a+x)^3.
    a, x = map(float, b.AXES[:2])
    radius = float(2*b.AXIS_SD[1])
    ref = ROWS["j0737-two-orbits"]["points"][0]["standard"]

    def rate(t):
        return ref*(t/x)*((a+t)/(a+x))**3

    lo, hi = x-radius, x+radius
    if not rate(hi) <= target <= rate(lo):
        raise ValueError("outside the two-error interval")
    for _ in range(48):
        mid = (lo+hi)/2
        if rate(mid) < target:
            hi = mid
        else:
            lo = mid
    return (lo+hi)/2


def projected(part):
    row = ROWS["j0737-two-orbits"]
    observed = row["points"][0]["observed"]
    low, high = row["band"]
    target = dict(centre=observed, lower=low-2.5e-7, upper=high-2.5e-7).get(part)
    a, x, days, e, tilt = b.AXES
    if target is None:
        x += dict(small=-2, nominal=0, large=2)[part]*b.AXIS_SD[1]
    else:
        x = axis(target)
    reference = b.double_reference(a, x, days, e, tilt)
    if target is not None and abs(reference-target) > 1.e-9:
        raise ArithmeticError("projected calibration")
    a, x, days, e, tilt = map(float, (a, x, days, e, tilt))
    T = days*b.DAY
    total = (tau/T)**2*((a+x)/cos(radians(tilt)))**3
    orbit = r.world.Orbit(total*x/(a+x), total*a/(a+x), T, e)
    y, check = predictions(orbit, 1.e12, reference, 1.e-9)
    return dict(axes=[a, x, days, e, tilt], target=target, observed=observed, band=row["band"],
                check=check, **score(y, 0., observed, row["band"], check["tolerance"]))


def controls():
    tests = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_matched", __package__+".test_reaction", __package__+".test_field"])
    result = unittest.TextTestRunner().run(tests)
    if not result.wasSuccessful() or result.skipped:
        raise ArithmeticError("failed controls")
    return result.testsRun


if __name__ == "__main__":
    if len(sys.argv) > 1:
        key = sys.argv[1]
        z = controls() if key == "tests" else distances() if key == "distance" else projected(key)
        evidence("reading", dict(parameters=dict(part=key), sources=SOURCES, row=z))
        verdict("diagnostic")
    else:
        packets, ids = r.collect("world-matched-run", dict(part=PARTS), lambda z: z["sources"] == SOURCES)
        rows = {k: packets[k,]["row"] for k in PARTS}
        d = rows["distance"]
        grid = Counter(v for scan in d["scans"] for v in scan["decisions"])
        counts = Counter(rows[k]["decision"] for k in PARTS[2:])
        marks = Counter(x["decision"] for x in d["markers"].values())
        evidence("summary", dict(sources=SOURCES, inputs=ids, distance=dict(grid), markers=dict(marks),
                                 projected=dict(counts), results=rows))
        verdict("gap" if any(u["gr_only"] or u["unresolved"] for u in (counts, grid, marks)) else "diagnostic")
