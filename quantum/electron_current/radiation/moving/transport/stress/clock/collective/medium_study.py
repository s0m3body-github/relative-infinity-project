"""Forward clock, source, radial force and finite range failures."""
import json
from pathlib import Path
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import medium
from .internal_study import CORE

HERE = Path(__file__).parent
FILES = [*CORE, medium.ARCHIVE, HERE/"first.json", HERE/"sizes.md", HERE/"size-push.json",
         *(HERE/n for n in ("medium.py", "internal_study.py", "test_medium.py", "test_internal.py"))]
PARTS = ["tests", "control"]
for kind in medium.TYPES:
    for count in (1, 2, 3):
        PARTS.extend(f"{kind}-{count}-{p}" for p in
                     [*medium.GRAPHS, *(f"source{i}" for i in range(2*count))])


def evaluate(part):
    if part in ("tests", "control"):
        return tests(__package__+(".test_medium" if part == "tests" else ".test_internal"))
    kind, n, mode = part.split("-")
    sample = medium.preparation(int(n), kind)
    if mode.startswith("source"):
        return medium.probe(sample, int(mode[6:]))
    return medium.scan(sample, mode)


def review(rows):
    flags, comparison = [], {}
    prior = json.loads((HERE/"first.json").read_bytes())["results"]
    point_error = 0.
    for kind in medium.TYPES:
        for n in (1, 2, 3):
            prefix = f"{kind}-{n}-"
            base = rows[prefix+"locked"]
            for s in range(2*n):
                for record in rows[prefix+f"source{s}"]["cases"]:
                    key = f'{record["radius"]}-{record["size"]}'
                    potential = base["shells"][key]["potential"][s]
                    if np.max(abs(np.add(record["read"], potential))) >= 1e-6:
                        flags.append(prefix+str(s))
            for tag in medium.GRAPHS:
                for r, current in rows[prefix+tag]["samples"].items():
                    old = prior[prefix+tag]["samples"][r]
                    for quantity in ("potential", "force"):
                        delta = np.max(abs(np.subtract(current[quantity], old[quantity])))
                        if delta >= 1e-9:
                            flags.append(f"{prefix}{tag}-{r}-{quantity}")
                        point_error = max(point_error, delta)
            comparison[prefix[:-1]] = {
                name: dict(gaps=rows[prefix+name]["gaps"],
                           pole=rows[prefix+name]["pole_error"],
                           distances={r: {k: v for k, v in data.items() if k not in ("force", "potential")}
                                      for r, data in rows[prefix+name]["samples"].items()})
                for name in medium.GRAPHS}
    fields = [r for r in rows.values() if "held" in r]
    return dict(comparison=comparison, point_error=point_error,
                integrated=max(r["quadrature"] for r in rows.values() if "quadrature" in r),
                source_error=max(r["error"] for r in fields),
                ratio_error=max(max(abs(t-1) for t in r["cases"][-1]["ratios"]) for r in fields),
                force_check=max(r["force_error"] for r in rows.values() if "force_error" in r),
                flags=flags)


if __name__ == "__main__":
    run("scale-medium", PARTS, FILES, evaluate, review)
