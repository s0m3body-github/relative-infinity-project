"""Historical comparisons and numerical controls for the finite exchange."""
from dataclasses import asdict, astuple
from math import floor, sqrt, isfinite
from pathlib import Path
import sys
import unittest

from foundations.five_dimensional_model.clock_and_fall import clocks as gradients
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from simulator import relational as r
from synthesis.relativity.parity import clocks as sr

HERE = Path(__file__).parent
PACKETS = {f"mass{m}-e{j}": (m, 10.**(-j)) for m in (1, 3) for j in (6, 4, 3, 2)}
BOOSTS = (-.8, -.338, 0., .338, .8)
PARTS = (*PACKETS, "orbit", "laboratory", "tests")
FILES = [HERE/name for name in ("protocol.md", "protocol-push.json", "inventory.json",
                                "audit.py", "test_audit.py")]
FILES += [Path(name) for name in ("simulator/relational.py", "simulator/test_relational.py",
                                   "simulator/world.py", sr.__file__, gradients.__file__)]
FILES.append(Path(gradients.__file__).with_name("Fig3.csv"))
SOURCES = {str(p.resolve().relative_to(Path.cwd())): sha(p) for p in FILES}


def shared_level(passed_independent_experiments):
    """For a specified common alternative only. No automatic withheld or removal credit."""
    n = len(set(passed_independent_experiments))
    return None if n == 0 else (2 if n == 1 else 3)


def lithium():
    # Table I in MHz. Work in ratios, with unit mass, to infer the two lines.
    parallel, anti = 777210326.98, 384225534.98
    x, y = 546455143., 546474960.7
    reference = sr.lithium("proper", 0.)
    beta = (parallel*y-anti*x)/(parallel*y+anti*x)
    p = beta/sqrt(1-beta**2)
    a = r.resonance(1., p, 1, x)
    b = r.resonance(1., p, -1, y)
    result = sr.reading((sqrt(a*b/(x*y))-1)*1.e9, reference["observed"], reference["sigma"])
    # Solve E-p = x/parallel and (E-p)(E+p) = 1 without using anti.
    fit = (parallel/x - x/parallel)/2
    conditional = r.resonance(1., fit, -1, y)
    return dict(result, unit="ppb", standard=reference, difference=result["predicted"]-reference["predicted"],
                inferred_beta=beta, absent=sr.lithium("absent", 0.), conditional_MHz=conditional,
                conditional_signed_MHz=conditional-anti, instrument_error_MHz=1.6,
                conditional_beta=fit/r.FLAT.energy(1., fit))


def sites():
    records = {}
    for z in (gradients.madison(), gradients.boulder()):
        c = z["calibration"]
        # At rest the conserved line energy is f * resonance. Differentiate
        # its logarithm with height. Identical constant rest gaps cancel.
        # The papers use the sign of the downward acceleration.
        line = r.resonance(1., 0., 1, 1.)
        slope = c["signed_local_gravity_m_s2"]/c["speed_of_light_m_s"]**2
        y = slope*line/line * 1.e17
        points = [dict(t, signed=y-t["observed"], difference=y-t["standard"],
                       z=(y-t["observed"])/t["observed_se"]) for t in z["comparison"]["points"]]
        records[z["case"]] = {
            "points": points, "calibration": c, "criterion": z["criterion"], "source": z["source"],
            "predicted": y, "unit": z["comparison"]["unit"], "pass": all(abs(t["z"]) <= 1 for t in points),
            "absent_pass": all(abs(t["observed"]) <= t["observed_se"] for t in points),
            "archive": z.get("archive_reduction"), "errors": z.get("primary_error_budget")}
    return records


def error(x, y):
    if not (isfinite(x) and isfinite(y)):
        raise ArithmeticError("nonfinite reading")
    return abs(x-y)/max(1., abs(y))


def boosted(hit, b):
    """Pull the local part of one impact back to the original inertial chart."""
    g = 1/sqrt(1-b*b)
    n = 2*hit.side-1
    return (g*(hit.time-b*hit.position), g*(hit.position-b*hit.time),
            hit.right if hit.side else hit.left, hit.excess,
            hit.incoming*g*(1-b*n), hit.outgoing*g*(1+b*n))


def compare(events, expected):
    return max(error(x, y) for a, b in zip(events, expected, strict=True)
               for x, y in zip(a, b, strict=True))


def exchange(mass, k):
    history = r.history(k, mass, 0., "coordinate")
    rest = [boosted(h, 0.) for h in history]
    d = r.intervals(history, r.LEFT)
    a = 1+2*k/mass
    ratio = a*(a+2*k)
    checks = dict(first=error(d[0], 2.), second=error(d[1]/d[0], ratio))
    flags, frames = [], []
    for b in BOOSTS:
        ref = r.history(k, mass, b, "coordinate")
        steps = {}
        for parameter in r.PARAMETERS:
            hs = ref if parameter == "coordinate" else r.history(k, mass, b, parameter)
            if [h.side for h in hs] != [1, 0]*8:
                flags.append(f"order {b} {parameter}")
            q = compare([astuple(h) for h in hs], [astuple(h) for h in ref])
            transformed = compare([boosted(h, b) for h in hs], rest)
            defect = max(h.defect for h in hs)
            phases = [0.] + [h.left for h in hs if h.side == 0]
            bins = [floor(z*256) for z in phases]
            widths = [(v-u)/256/r.LEFT for u, v in zip(bins, bins[1:])]
            e = max(abs(x-y) for x, y in zip(r.intervals(hs, r.LEFT), widths, strict=True))
            if e > 1/(256*r.LEFT):
                flags.append(f"bin {b} {parameter}")
            steps[parameter] = dict(relabel=q, boost=transformed, balance=defect, bin_error=e)
        frames.append(dict(boost=b, steps=steps))
    for key in ("relabel", "boost", "balance"):
        checks[key] = max(s[key] for f in frames for s in f["steps"].values())
    flags += [key for key, x in checks.items() if not x < 1.e-9]
    if not d[1] > d[0]:
        flags.append("fixed period retained")
    hands = [h.left % 1 for h in history if not h.side]
    # The same hand admits an extra whole turn between successive returns.
    alias = [[z/r.LEFT, (z+1)/r.LEFT] for z in hands]
    return dict(mass=mass, k=k, frames=frames, checks=checks, flags=flags,
                source=asdict(r.prepare(k, mass, 0.)[1]), history=[asdict(h) for h in history],
                intervals=d, expected_ratio=ratio, measured_ratio=d[1]/d[0],
                fixed_period_error=d[1]-2, wrong_calibration=r.intervals(history, 5.),
                wrapped_duration_examples=alias, interval_error_bound=1/(256*r.LEFT))


def evaluate(part):
    if part in PACKETS:
        return exchange(*PACKETS[part])
    if part == "orbit":
        z = [r.orbital_echo(radius, n) for radius in (12, 24, 48) for n in (32, 128, 512)]
        return dict(rows=z, flags=[(t["radius"], t["panels"], key) for t in z
                                   for key in ("flight_error", "force_error", "orbit_error", "phase_error")
                                   if (key != "flight_error" or t["panels"] == 512) and not t[key] < 1.e-8])
    if part == "laboratory":
        li, lab = lithium(), sites()
        flags = [name for name, row in lab.items() if not row["pass"] or row["absent_pass"]]
        if not li["pass"] or li["absent"]["pass"]:
            flags.append("lithium")
        return dict(lithium=li, sites=lab, flags=flags)
    if part != "tests":
        raise ValueError(part)
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_audit", "simulator.test_relational", "simulator.test_world",
         "simulator.test_clock_and_fall"])
    result = unittest.TextTestRunner().run(suite)
    return dict(tests=result.testsRun,
                flags=[(t.id(), details) for t, details in result.failures+result.errors+result.skipped])


def summary():
    from rip_queue.parallel_reductions import parents
    packets, inputs = parents("world-relational-run")
    rows = {}
    for par, files in packets:
        packet = files["reading.json"]
        if par != packet["parameters"] or packet["sources"] != SOURCES:
            raise ValueError("unmatched inputs")
        rows[par["part"]] = packet["row"]
    if set(rows) != set(PARTS):
        raise ValueError("incomplete trial set")
    flags = {part: row["flags"] for part, row in rows.items() if row["flags"]}
    for m in (1, 3):
        ks = [rows[name] for name, (mass, _) in PACKETS.items() if mass == m]
        if any(x["intervals"][1] >= y["intervals"][1] for x, y in zip(ks, ks[1:])):
            flags[f"mass{m}"] = ["no physical response to increased packet energy"]
    maxima = {key: max(rows[name]["checks"][key] for name in PACKETS)
              for key in ("first", "second", "relabel", "boost", "balance")}
    sites_passed = [name for name, z in rows["laboratory"]["sites"].items() if z["pass"]]
    return dict(sources=SOURCES, inputs=inputs, results=rows, flags=flags, maximum=maxima,
                shared_stationary_level=shared_level(sites_passed) if not flags else None,
                scope="Only the stationary gradient uses the two independent sites. Lithium is supplemental.")


if __name__ == "__main__":
    if len(sys.argv) == 2:
        part = sys.argv[1]
        data = evaluate(part)
        evidence("reading", dict(parameters=dict(part=part), sources=SOURCES, row=data))
    else:
        data = summary()
        evidence("summary", data)
    verdict("gap" if data["flags"] else "diagnostic")
