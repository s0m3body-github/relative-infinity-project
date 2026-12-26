"""Report every source form factor, open channel and independent derivative."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..signals.odd_study import CORE as PREVIOUS
from . import cavity as c

HERE = Path(__file__).parent
FILES = [*PREVIOUS, *(HERE/f for f in ("protocol.md", "forecast-push.json", "cavity.py",
          "test_cavity.py", "../signals/odd_study.py", "../signals/test_odd.py",
          "../signals/tails.json", "../signals/arrivals.json"))]
PARTS = ["tests", "control"]+[f"{kind}-{tag}-{held}-{a}-{n}" for kind in ("local", "internal")
        for tag in c.VARIANTS for held in (0, 1) for a in c.RADII for n in c.ORDERS]


def evaluate(part):
    if part in ("control", "tests"):
        name = __package__+".test_cavity" if part == "tests" else __package__.rsplit(".", 1)[0]+".signals.test_odd"
        return tests(name)
    kind, variant, held, a, n = part.split("-")
    return c.trial(kind, variant, int(held), int(a), int(n))


def review(rows):
    flags, comparison, residual = [], {}, 0.
    for a in c.RADII:
        trials = []
        for key in PARTS[2:]:
            r = rows[key]
            if r["a"] != a or r["n"] != max(c.ORDERS):
                continue
            old = rows[key.rsplit("-", 1)[0]+"-"+str(min(c.ORDERS))]
            for k in ("root", "real", "spring", "imag", "margin"):
                residual = max(residual, abs(old[k]-r[k]))
            residual = max(residual, abs(r["harmonic"]["floor"]-old["harmonic"]["floor"]))
            trials.append(r)
        comparison[a] = dict(root=trials[0]["root"], minimum_margin=min(t["margin"] for t in trials),
                              translation=max(t["error"] for t in trials),
                              harmonic=[t["harmonic"]["floor"] for t in trials],
                              power=[t["radiation"]["center"]["power"] for t in trials],
                              detuned=min(t["radiation"][k]["power"] for t in trials for k in ("lower", "upper")))
    if residual >= 1e-10:
        flags.append("resolution")
    return dict(comparison=comparison, residual=residual, flags=flags)


if __name__ == "__main__":
    run("scale-cavity", PARTS, FILES, evaluate, review)
