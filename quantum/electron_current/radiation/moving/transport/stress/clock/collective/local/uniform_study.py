"""Keep the change of profile and the pinned transfer separate."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .chain_study import HERE, PARTS, FILES as EARLIER
from . import uniform as u

FILES = [*EARLIER, *(HERE/f for f in ("chain_study.py", "springs.json", "uniform.md",
         "uniform-push.json", "uniform.py", "test_uniform.py"))]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_chain" if part == "control" else ".test_uniform"))
    kind, variant, held, n = part.split("-")
    return u.trial(kind, variant, int(held), int(n))


def review(rows):
    report = {}
    for n in u.chain.PITCH:
        cases = [rows[k] for k in PARTS if k.endswith("-"+str(n))]
        values = {key: sorted(r[key] for r in cases) for key in
                  ("shift", "kappa", "unsupported", "spread", "residual")}
        report[n] = dict(**values, own=max(r["own"]["leak"] for r in cases),
                         fixed=sorted(r["fixed"]["leak"] for r in cases))
    return dict(pitch=report, flags=[])


if __name__ == "__main__":
    run("scale-uniform", PARTS, FILES, evaluate, review)
