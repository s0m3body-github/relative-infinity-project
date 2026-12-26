"""Independently score the free evolution and the switched receiver."""
from math import pi
from pathlib import Path
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .beat import Pair, peak, readout
from .poles import ETAS, stationary

HERE = Path(__file__).parent
FILES = [HERE.parent/"rule.py", *(HERE/f for f in (
    "poles.py", "beat.py", "test_clock.py", "protocol.md", "forecast-push.json"))]
CONTACTS = {"blank": (1., 0.), "half": (1., pi/4), "full": (1., pi/2),
            "short": (.5, pi/2), "long": (2., pi/2), "identity": (1., pi/2, True)}
PARTS = ["tests", *(f"trace-{l}-{n}" for l in (128, 256) for n in (2, 4, 8)),
         *(f"read-{l}-{n}-{c}" for l, n in [(128, 2), (256, 2), (128, 4)] for c in CONTACTS),
         "read-256-4-full", "stationary", "unmixed"]


def continuum():
    rows = [stationary(x) for x in (*ETAS, 0.)]
    r = rows[0]
    flags = []
    if (peak(np.array(r["masses"])-[.979640692682, .980356707217]) >= 1e-10
            or abs(r["visibility"]-.999963139189) >= 1e-10
            or abs(r["period"]-8775.220338) >= 1e-4):
        flags.append("pole")
    if any(max(x["spatial_error"], x["overlap_error"]) >= 1e-10 for x in rows):
        flags.append("spatial")
    if any(abs(x["period"]/t-1) >= .001 for x, t in zip(rows[1:3], (87752, 877517))):
        flags.append("small-gap")
    return dict(levels=rows, flags=flags)


def trace(length, n, eta=.01):
    pair = Pair(length, 1/n, eta)
    ref = stationary(eta)
    t = np.linspace(0, 2*(ref["period"] or 8775.), 33)
    readings = []
    norm = drift = law = mismatch = 0.
    for phase in np.arange(4)*pi/2:
        x = pair.evolve(pair.coherent(phase), t)
        energy = pair.energy@(abs(x)**2)
        norm = max(norm, peak((abs(x)**2).sum(axis=0)-1))
        drift = max(drift, peak(energy-energy[0]))
        p = pair.population(x)
        readings.append(p)
        law = max(law, peak(p-(1+pair.visibility*np.cos(pair.gap*t-phase))/2))
        mismatch = max(mismatch, peak(p-(1+ref["visibility"]*np.cos(ref["gap"]*t-phase))/2))
    p = np.array(readings)
    level = pair.evolve(np.eye(1, 2*pair.n)[0], t)
    control = max(peak(p[0]+p[2]-1), peak(p.mean(axis=0)-.5), peak(pair.population(level)-.5))
    period = 2*pi/pair.gap if eta else None
    diff = abs(period/ref["period"]-1) if eta else 0.
    minimum = pair.population(pair.evolve(pair.coherent(), np.array([period/2 if eta else 0.])))[0]
    flags = []
    if max(norm, drift, control, law) >= 1e-9 or pair.residual >= 1e-8:
        flags.append("propagator")
    if not eta and peak(p[0]-1) > 1e-9:
        flags.append("zero")
    if (length, n) == (256, 8) and (mismatch >= .002 or diff >= .0002
                                  or abs(minimum-ref["minimum"]) >= 1e-6):
        flags.append("refinement")
    return dict(period=period, relative=diff, minimum=minimum, sampled_min=p[0].min(),
                strength=pair.strength, gap=pair.gap, visibility=pair.visibility,
                phase_error=mismatch, norm=norm, law=law, energy=drift, residual=pair.residual,
                controls=control, times=t.tolist(), channels=p.tolist(), flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_clock")
    if part == "stationary":
        return continuum()
    if part == "unmixed":
        return trace(128, 2, 0.)
    mode, length, n, *label = part.split("-")
    if mode == "trace":
        return trace(int(length), int(n))
    return readout(Pair(int(length), 1/int(n), .01), *CONTACTS[label[0]])


def review(rows):
    full = [v for k, v in rows.items() if k.endswith(("-full", "-short", "-long"))]
    reads = [v for k, v in rows.items() if k.startswith("read-")]
    return dict(finest={k: rows["trace-256-8"][k] for k in (
                "period", "relative", "minimum", "phase_error", "visibility")},
                range=min(v["range"] for v in full), error=max(v["error"] for v in reads),
                disturbance=max(v["disturbance"] for v in reads),
                balance=max(v["balance"] for v in reads),
                flags=[k for k, v in rows.items() if v["flags"]])


if __name__ == "__main__":
    run("bound-beat", PARTS, FILES, evaluate, review)
