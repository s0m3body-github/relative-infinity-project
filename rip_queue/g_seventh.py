"""Transfer the first strict 1,886-condition distribution without refitting."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import g_forecast as p
from .data import save, sha
from .g_return import jsonable

ROOT, rec = p.ROOT, p.rec
NAME = "extended/0.0/merged/1886"


def frozen():
    for line in (ROOT / "follow.sha256").read_text().splitlines():
        digest, file = line.split()
        if sha(file) != digest:
            raise ValueError(file)
    trial = rec.read(ROOT / "seventh.json")
    return {NAME: dict(mix=trial["trial"], level=trial["level"])}


def check(k, which):
    source = ROOT / f"{which}-{k}.json"
    old = rec.read(source)
    atom = rec.assemble(k, which)
    result = p.predict(atom, frozen())
    result.update(
        source=sha(source),
        freeze=sha(ROOT / "follow.sha256"),
        code=[sha(m) for m in (__file__, p.__file__)],
    )
    new = result["tests"][NAME]
    if which == "base":
        t = rec.read(ROOT / "seventh.json")
        for a, b in [
            (new["counts"], t["scores"]["atom-" + k]["counts"]),
            (new["third"]["prediction"], t["third"]["atom-" + k]["prediction"]),
        ]:
            np.testing.assert_allclose(a, b, rtol=0.0, atol=2.0e-9)
    np.testing.assert_allclose(
        old["background"]["q"], result["background"]["q"], rtol=0.0, atol=1.0e-10
    )
    r = new["third"]
    print(
        k,
        which,
        new["merged"],
        new["absolute"]["value"],
        new["missed"],
        r["original"]["passes"],
        r["adjusted"]["missed"],
        r["least"],
        r["most"],
        flush=True,
    )
    save(ROOT / f"seventh-{which}-{k}.json", jsonable(result))


if __name__ == "__main__":
    for key in sys.argv[2:] or ("A", "H"):
        check(key, sys.argv[1])
