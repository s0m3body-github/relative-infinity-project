"""Launch from rest through two spatial ports, counting every pulse."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .chain_study import HERE, FILES as EARLIER
from . import chain as m

FILES = [*EARLIER, *(HERE/f for f in ("chain_study.py", "test_pump.py", "springs.json"))]
PARTS = ["tests", "control"]+[f"{kind}-{tag}-{held}-{mode}-{cycles}-{n}"
        for cycles in reversed(m.PERIODS) for n in reversed(m.PITCH)
        for kind in ("local", "internal") for tag in m.c.VARIANTS for held in (0, 1) for mode in m.PORTS]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_chain" if part == "control" else ".test_pump"))
    kind, variant, held, mode, cycles, n = part.split("-")
    n, cycles, held = int(n), int(cycles), int(held)
    s = m.Chain(kind, variant, held, n, cycles)
    # Reserve full histories for the prior sign test plus three transfer cases.
    keep = (kind == "local" and variant == "shared" and held == 1 and n == 32 or
            cycles == 16 and mode == "layer" and n >= 16 and held == int(kind == "local"))
    row = s.evolve(mode, keep)
    flags = []
    if not 0 < row["fraction"] <= 1+1e-10 or row["defect"] >= 1e-8 or row["drift"] >= 1e-8:
        flags.append("energy")
    if row["precursor"] > 1e-12:
        flags.append("front")
    return dict(**row, kind=kind, held=held, variant=variant, flags=flags)


def review(rows):
    flags, comparison, deltas = [], {}, {}
    for mode in m.PORTS:
        comparison[mode] = {}
        for cycles in m.PERIODS:
            group = [k for k in PARTS if k.endswith(f"-{mode}-{cycles}-32")]
            trials = [rows[k] for k in group]
            values = {}
            for name in ("fraction", "pulse", "leak", "late", "force", "positive", "returned", "defect", "drift"):
                v = [r[name] for r in trials]
                values[name] = [min(v), max(v)]
            comparison[mode][cycles] = values
            if cycles == 16 and mode == "layer":
                for k in group:
                    r, old = rows[k], rows[k.replace("-16-32", "-0-32")]
                    if r["pulse"] >= old["pulse"] or r["fraction"] <= old["fraction"]:
                        flags.append(k)
        def change(n, tag):
            return max(abs(rows[k][tag]-rows[k.rsplit("-", 1)[0]+"-"+str(n//2)][tag])
                       for k in PARTS if "-"+mode+"-" in k and k.endswith("-"+str(n)))
        deltas[mode] = {tag: [change(n, tag) for n in (16, 32)]
                        for tag in ("fraction", "pulse", "late", "interior")}
    return dict(comparison=comparison, changes=deltas, flags=flags)


if __name__ == "__main__":
    run("scale-pump", PARTS, FILES, evaluate, review)
