"""Perturb the two exchange eigenchannels in one static diagonal metric."""
from pathlib import Path
import json

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..metric import MetricRing

HERE = Path(__file__).parent
PREVIOUS = HERE.parent/"records/interval.json"
FILES = [PREVIOUS, HERE/"test_interval.py", HERE/"protocol.md", HERE/"forecast-push.json",
         *(HERE.parent/name for name in ("metric.py", "rule.py", "spectrum.py"))]
GRIDS = [(s, n, 128) for n in (12, 24, 48) for s in ("lapse", "strain")]
GRIDS += [(s, 24, 256) for s in ("lapse", "strain")] + [("frozen", 48, 128)]
PARTS = ["tests", *(f"{s}-{n}-{r}-{j}" for s, n, r in GRIDS for j in (99, 101))]


def field(source, n, periods, j):
    law = "frozen" if source == "frozen" else "bare"
    ring = MetricRing(2.59951690178, n, periods, "strain" if law == "frozen" else source)
    ring.lam *= j/100
    flat = ring.solve(0., law)
    readings, slopes = [], []
    drift = abs(flat["even"]-flat["odd"])
    for eps in (.002, .001, .0005):
        a, b = [ring.solve(sign*eps, law) for sign in (1, -1)]
        drift = max(drift, abs(a["even"]-b["odd"]), abs(a["odd"]-b["even"]))
        readings.extend((a, b))
        slopes.append(((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps))
    coarse, fine = [(4*b-a)/3 for a, b in zip(slopes, slopes[1:])]
    spectra = [flat, *readings]
    margin = min(row["margin"] for row in spectra)
    isolation = min(row["threshold"]-max(row["even"], row["odd"]) for row in spectra)
    flags = [label for label, good in (("parity", drift < 1e-9), ("field", abs(fine-coarse) < 1e-7),
             ("stability", margin > 0), ("bound", isolation > 0)) if not good]
    return dict(multiplier=j/100, source=source, n=n, periods=periods, flat=flat, samples=readings,
                coarse=coarse, fine=fine, slopes=slopes, margin=margin, isolation=isolation,
                exchange=drift, flags=flags)


def combine(upper, lower):
    def rest(row):
        return (row["flat"]["even"]+row["flat"]["odd"])/2
    gap = rest(upper)-rest(lower)
    if gap <= 0:
        raise ValueError("Inverted levels")
    coarse, fine = [(upper[k]-lower[k])/gap for k in ("coarse", "fine")]
    return dict(gap=gap, slope=fine, field=abs(fine-coarse))


def review(rows):
    earlier = json.loads(PREVIOUS.read_bytes())["audit"]
    if earlier["flags"] != ["bare", "half"]:
        raise ValueError("Lost both original pitch controls")
    values, flags, closure = {}, [], {}
    for src, n, r in GRIDS:
        tag = f"{src}-{n}-{r}"
        values[tag] = combine(*(rows[f"{tag}-{j}"] for j in (99, 101)))
    for n, label in ((24, "coarse"), (48, "fine")):
        total = sum(values[f"{key}-{n}-128"]["slope"] for key in ("lapse", "strain"))
        delta = total-earlier["intervals"]["bare"][label]["fine"]
        closure[str(n)] = delta
        if abs(delta) >= 1e-6:
            flags.append("closure-"+label)
    box = {s: abs(values[s+"-24-128"]["slope"]-values[s+"-24-256"]["slope"])
           for s in ("lapse", "strain")}
    if max(box.values()) >= 2e-6:
        flags.append("volume")
    for key, target in (("lapse", .173535), ("strain", 0.)):
        if abs(values[key+"-48-128"]["slope"]-target) >= 1e-4:
            flags.append(key)
    if abs(values["frozen-48-128"]["slope"]) <= 1e-4:
        flags.append("contact")
    return dict(intervals=values, closure=closure, box=box, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_interval")
    src, n, r, j = part.split("-")
    return field(src, int(n), int(r), int(j))


if __name__ == "__main__":
    run("bound-interval", PARTS, FILES, evaluate, review)
