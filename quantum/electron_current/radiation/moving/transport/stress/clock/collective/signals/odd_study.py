"""Preserve both signs of the differential coupling and both quadrature grids."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .. import doublet, medium
from . import odd

HERE = Path(__file__).parent
BASE = HERE.parent
CORE = [HERE/"protocol.md", HERE/"forecast-push.json", HERE/"odd.py", odd.PARENT,
        *(BASE/s for s in ("doublet.py", "medium.py", "internal.py", "internal.json",
                           "medium.json", "../poles.py", "../neutral.py", "../../rule.py",
                           "../response/source.py", "../response/certificate.py", "../dressing/contact.py"))]
FILES = [*CORE, HERE/"test_odd.py", BASE/"test_doublet.py", BASE/"test_medium.py"]
PARTS = ["tests", "control"]+[f"{kind}-{n}-{case}-{grid}"
        for kind in medium.TYPES for n in (1, 2, 3) for case in doublet.ETAS for grid in ("fine", "wide")]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_odd")
    if part == "control":
        base = __package__.rsplit(".", 1)[0]
        return tests(base+".test_doublet", base+".test_medium")
    kind, n, case, grid = part.split("-")
    return odd.trial(kind, int(n), case, grid)


def review(rows):
    flags, comparison, remap = [], {}, 0.
    for kind in medium.TYPES:
        for n in (1, 2, 3):
            prefix = f"{kind}-{n}-"
            def at(tag, grid="fine"):
                return rows[prefix+tag+"-"+grid]["results"]["30-8"]
            for case in doublet.ETAS:
                remap = max(remap, abs(at(case)["radius"]-at(case, "wide")["radius"]))
            def growth(name):
                return at("tiny")["samples"][name]["quadratic"]/at("small")["samples"][name]["quadratic"]
            ratios = {name: growth(name) for name in ("tenth", "root", "eta")}
            if n == 3 and not (9 < ratios["tenth"] < 11 and .9 < ratios["root"] < 1.1
                               and .09 < ratios["eta"] < .11):
                flags.append("growth-"+prefix)
            comparison[prefix[:-1]] = dict(growth=ratios,
                radius=[at(c)["radius"] for c in doublet.ETAS])
    return dict(catalogues=comparison, remap=remap, flags=flags)


if __name__ == "__main__":
    run("scale-odd", PARTS, FILES, evaluate, review)
