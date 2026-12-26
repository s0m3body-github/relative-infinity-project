"""Separate lapse, strain and missing contact with independent periodic pole solves."""
import json
from .study import FILES, HERE, CLOCK, run, tests
from .components import static, METRIC, TAGS
from .contact import TRANSFERS
from ..interval import combine
from ...metric import MetricRing

STRESS = CLOCK.parent
OLD = STRESS/"transverse/maxwell"
SOURCES = FILES+[HERE/f for f in ("study.py", "components.py", "test_components.py", "results.json")]
SOURCES += [STRESS/f for f in ("rule.py", "metric.py", "spectrum.py", "response.py", "clock/interval.py")]
SOURCES += [OLD/f for f in ("interval.py", "study.py", "refine.py", "refined.json", "results.json")]
SIZES = (96, 144)
CHANNELS = ("time", "strain", "frozen", "bare")
PARTS = ["tests", *TAGS]+[f"{mode}-{tag}-{n}-{j}" for n in SIZES for tag in TAGS
                          for mode in CHANNELS for j in (99, 101)]


def signals(mode, tag, n, j):
    source = dict(time="lapse", strain="strain", frozen="strain", bare="both")[mode]
    q = TRANSFERS[tag]
    ring = MetricRing(q, n, 4, source)
    law = "frozen" if mode == "frozen" else "bare"
    ring.lam *= j/100
    flat = ring.solve(0., law)
    drift = abs(flat["even"]-flat["odd"])
    samples, slopes = [], []
    for eps in (.00025, .000125, .0000625):
        a, b = [ring.solve(sign*eps, law) for sign in (1, -1)]
        samples.extend((a, b))
        drift = max(drift, abs(a["even"]-b["odd"]), abs(a["odd"]-b["even"]))
        slopes.append(((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps))
    coarse, fine = [(4*b-a)/3 for a, b in zip(slopes, slopes[1:])]
    spectra = [flat, *samples]
    margin = min(row["margin"] for row in spectra)
    isolation = min(row["threshold"]-max(row["even"], row["odd"]) for row in spectra)
    flags = [label for label, good in (("parity", drift < 1e-9), ("stability", margin > 0),
             ("bound", isolation > 0)) if not good]
    return dict(q=q, n=n, periods=4, pitch=ring.h, strength=ring.lam, channel=j,
                flat=flat, samples=samples, slopes=slopes, coarse=coarse, fine=fine,
                margin=margin, isolation=isolation, exchange=drift, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_components")
    if part in TAGS:
        q = TRANSFERS[part]
        grids = [(n, 4) for n in (*SIZES, 192, 384, 768, 1536)]+[(96, 8)]
        return dict(q=q, grids={f"{n}-{r}": {k: static(q, n, r, k) for k in METRIC}
                                for n, r in grids}, flags=[])
    mode, tag, n, j = part.split("-")
    return signals(mode, tag, int(n), int(j))


def review(rows):
    first = json.loads((OLD/"results.json").read_bytes())
    second = json.loads((OLD/"refined.json").read_bytes())
    if first["flags"] != {"review": ["pitch-left"]} or second["flags"]:
        raise ValueError("lost original comparison")
    flags, comparison, errors = [], {}, []
    for tag in TAGS:
        grids = rows[tag]["grids"]
        comparison[tag] = {}
        for label, g in grids.items():
            for joint, time in (("bare", "time"), ("half", "lapse")):
                errors.append(abs(g[joint]["beat"]-g[time]["beat"]-g["strain"]["beat"]))
            if label.endswith("-4"):
                old = second["results"][tag]["grids"][label]
                errors.extend(abs(old[key]-g[key]["beat"]) for key in ("bare", "half"))
        for n in SIZES:
            key = f"{n}-4"
            data = {mode: combine(*(rows[f"{mode}-{tag}-{n}-{j}"] for j in (99, 101)))
                    for mode in CHANNELS}
            old = second["audit"]["comparison"][tag]["updated"][str(n)]
            data["half"] = {k: old[k] for k in ("gap", "slope", "field")}
            if any(abs(x["gap"]-grids[key]["half"]["gap"]) > 1e-10 for x in data.values()):
                raise ValueError("flat calibration mismatch")
            values = {k: r["slope"] for k, r in data.items()}
            values["lapse"] = values["time"]+values["half"]-values["bare"]
            closure = values["half"]-values["lapse"]-values["strain"]
            difference = {k: v-grids[key][k]["beat"] for k, v in values.items()}
            if max(abs(closure), *map(abs, difference.values())) >= 1e-5:
                flags.append(f"spectrum-{tag}-{n}")
            if abs(values["frozen"]-values["strain"]) <= .01:
                flags.append(f"contact-{tag}-{n}")
            comparison[tag][str(n)] = dict(spectra=data, values=values, closure=closure,
                                             difference=difference)
        fine = grids["1536-4"]
        if abs(fine["strain"]["beat"]) >= .0001:
            flags.append("strain-"+tag)
    if max(errors) >= 1e-7:
        flags.append("derivative")
    return dict(comparison=comparison, derivative=max(errors), flags=flags)


if __name__ == "__main__":
    run("bound-components", PARTS, SOURCES, evaluate, review)
