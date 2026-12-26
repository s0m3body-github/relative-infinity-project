"""Test the two source directions separately, then check their sum against prior data."""
import json
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .metric import MetricRing
from .splitting import Q, STEPS

HERE = Path(__file__).parent
PRIOR = HERE/"records/splitting.json"
FILES = [PRIOR, HERE.parents[1]/"observation-push.json", *(HERE/f for f in (
    "metric-protocol.md", "metric.py", "test_metric.py", "spectrum.py", "rule.py",
    "continuum.py", "response.py", "splitting.py"))]
GRIDS = [(key, n, 128) for n in (48, 24, 12) for key in Q] + [("null", 24, 256)]
PARTS = ["tests", *(f"{source}-{key}-{n}-{r}" for key, n, r in GRIDS
                    for source in ("lapse", "strain")), "frozen-null-48-128"]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_metric")
    source, key, n, periods = part.split("-")
    law = "frozen" if source == "frozen" else "bare"
    ring = MetricRing(Q[key], int(n), int(periods), "strain" if law == "frozen" else source)
    flat = ring.solve(0., law)
    mean = (flat["even"]+flat["odd"])/2
    exchange = abs(flat["even"]-flat["odd"])
    samples, slopes = [], []
    for eps in STEPS:
        a, b = [ring.solve(sign*eps, law) for sign in (1, -1)]
        samples.extend((a, b))
        exchange = max(exchange, abs(a["even"]-b["odd"]), abs(a["odd"]-b["even"]))
        slopes.append(((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps*mean))
    coarse, fine = [(4*b-a)/3 for a, b in zip(slopes, slopes[1:])]
    spectra = [flat, *samples]
    margin = min(z["margin"] for z in spectra)
    gap = min(z["threshold"]-max(z["even"], z["odd"]) for z in spectra)
    flags = [label for label, good in (("stability", margin > 0), ("isolation", gap > 0),
             ("parity", exchange < 1e-9), ("field", abs(fine-coarse) < 1e-7)) if not good]
    return dict(source=source, Q=ring.q, n=ring.n, periods=ring.periods, h=ring.h,
                flat=flat, samples=samples, slopes=slopes, fine=fine, coarse=coarse,
                margin=margin, gap=gap, exchange=exchange, flags=flags)


def review(rows):
    from .continuum import normalization, reading
    from .response import cutoff
    old = json.loads(PRIOR.read_bytes())
    if old["audit"]["flags"] != ["half-high"]:
        raise ValueError("lost original volume gap")
    _, norm = normalization(40, .02)
    comparisons, flags = {}, []
    for key, n, r in GRIDS:
        tag = f"{key}-{n}-{r}"
        a, b = (rows[src+"-"+tag] for src in ("lapse", "strain"))
        target = reading(Q[key])["minimal"]
        prior = old["results"].get("bare-"+tag)
        difference = None
        if prior:
            difference = a["fine"]+b["fine"]-prior["fine"]
            if abs(difference) >= 1e-7:
                flags.append("sum-"+tag)
        expected = float(-cutoff()*a["h"]**2/(norm*(.98**2+Q[key]**2/4)))
        err = a["fine"]-target
        comparisons[tag] = dict(lapse=a["fine"], strain=b["fine"], target=target,
                                lapse_error=err, closure=difference, predicted_strain=expected)
        if n == 48:
            if abs(b["fine"]) >= 2e-6 or abs(err) >= 2e-6:
                flags.append("continuum-"+key)
            if key != "null" and a["fine"]*target <= 0:
                flags.append("sign-"+key)
            if key == "null":
                if abs(b["fine"]/expected-1) >= .1:
                    flags.append("strain coefficient")
                if abs(err/expected) >= .1:
                    flags.append("lapse residual")
    box = {src: abs(rows[src+"-null-24-128"]["fine"]-rows[src+"-null-24-256"]["fine"])
           for src in ("lapse", "strain")}
    if max(box.values()) >= 2e-6:
        flags.append("volume")
    frozen = rows["frozen-null-48-128"]["fine"]
    if frozen <= .01:
        flags.append("missing contact")
    return dict(flags=flags, comparisons=comparisons, box=box, frozen=frozen)


if __name__ == "__main__":
    run("emitter-metric", PARTS, FILES, evaluate, review)
