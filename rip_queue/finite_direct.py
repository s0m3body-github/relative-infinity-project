"""Reconstruct the successful original Williams optical cut with all beam checks."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from . import finite_replay as fr
from .data import save, sha
from .g_return import jsonable

ROOT = fr.ROOT
fj = fr.tx.fj


def study():
    folder = ROOT / "williams"
    folder.mkdir(exist_ok=True)
    for k in ("brain", "brain-d1", "brain-d2", "beam"):
        dest = folder / k
        if not dest.exists():
            dest.symlink_to("../" + k, target_is_directory=True)
        if dest.resolve() != (ROOT / k).resolve():
            raise ValueError("Mismatched off-center inputs")
    data, cat, ranges, docs = fj.inputs([*fr.tj.KEYS, "spin-alt"])
    report = json.loads((ROOT / "absolute.json").read_bytes())
    if report["docs"] != docs:
        raise ValueError("Altered control panel")
    example = report["tests"]["all/williams"]
    result = fr.tx.evaluate(data, example, cat)
    if sum(result["passed"].values()) != 950:
        raise ArithmeticError("Incomplete transfer")
    for k in [*fr.tj.scan.NAMES, *fr.tj.FOLDS]:
        t = result["scores"][k]
        if t["original"] != 64 or t["absolute"]["support"] != "williams":
            raise ArithmeticError("Lost direct support")
    print(result["passed"], result["mass"], len(example["mix"]), flush=True)
    save(
        folder / "transfer.json",
        jsonable(
            dict(
                code=sha(__file__),
                source=sha(ROOT / "absolute.json"),
                tests={"williams/direct/both": result},
            )
        ),
    )
    del data, cat
    fr.study(folder)


if __name__ == "__main__":
    study()
