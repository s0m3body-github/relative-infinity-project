"""Separate relative momentum in the binding kernel from external transfer."""
from pathlib import Path
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import internal as model

HERE = Path(__file__).parent
CLOCK = HERE.parent
CORE = [*(HERE/n for n in ("protocol.md", "forecast-push.json", "internal.py")),
        *(CLOCK/n for n in ("neutral.py", "poles.py", "response/source.py",
                            "response/certificate.py", "source_study.py", "dressing/contact.py")),
        CLOCK.parent/"rule.py"]
FILES = [*CORE, HERE/"test_internal.py", CLOCK/"dressing/test_contact.py",
         CLOCK/"dressing/signed.py", CLOCK/"test_source.py", CLOCK/"records/source.json"]
PARTS = ["tests", "controls"]
PARTS += [f"{mode}-{n}-{key}" for mode in ("rest", "local", "slow", "fast")
          for n in (1, 2, 3) for key in model.GRIDS]
PARTS += [f"perturb-{n}-{j}" for n in (1, 2, 3) for j in range(2*n)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_internal")
    if part == "controls":
        clock = __package__.rsplit(".", 1)[0]
        return tests(clock+".dressing.test_contact", clock+".test_source")
    mode, count, key = part.split("-")
    n = int(count)
    if mode == "perturb":
        return model.perturb(n, int(key))
    if mode in ("slow", "fast"):
        return model.motion(n, key, .1 if mode == "slow" else .4)
    return model.rest(n, key, mode == "local")


def review(rows):
    flags, comparison = [], {}
    for n in (1, 2, 3):
        fine = rows[f"rest-{n}-fine"]
        moves = {tag: rows[f"{tag}-{n}-fine"]["rows"]["internal"]["error"]
                 for tag in ("slow", "fast")}
        errors = {}
        for key in ("coarse", "medium", "wide"):
            other = rows[f"rest-{n}-{key}"]
            delta = {k: np.max(np.abs(np.subtract(other[k], fine[k])))
                     for k in ("masses", "ratios", "charges")}
            if key != "coarse" and (delta["masses"] >= 1e-6 or delta["ratios"] >= .01):
                flags.append(f"resolution-{n}-{key}")
            errors[key] = delta
        comparison[n] = dict(g=fine["g"], margin=fine["margin"], masses=fine["masses"],
                             changes=fine["flat_change"], ratios=fine["ratios"][0],
                             local=rows[f"local-{n}-fine"]["ratios"][0], motion=moves,
                             resolution=errors, scale=fine["scale_error"])
    return dict(catalogues=comparison,
                perturbation=max(r["max_error"] for r in rows.values() if "max_error" in r),
                flags=flags)


if __name__ == "__main__":
    run("internal-transfer", PARTS, FILES, evaluate, review)
