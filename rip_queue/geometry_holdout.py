"""Dense reconstruction of the enlarged fit and tests away from the fitted energy."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from . import geometry_stress as st
from . import geometry_probe as probe
from . import geometry_verify as verify
from .data import save, sha
from .g_return import jsonable


def restrict(names, t):
    if names != [v[:3] for v in st.columns()]:
        raise ValueError("Unexpected energy or order")
    return verify.subset(
        names[:570],
        dict(
            weights=t["weights"],
            all_signed=t["full_signed"][:570],
            full_signed=t["full_signed"][:570],
        ),
        "all",
    )


def study(source, extra, stress, beam, out, energies):
    info = json.loads(stress.read_bytes())
    if info["stress"] != sha(st.__file__) or info["code"] != sha(st.ga.__file__):
        raise ValueError("Changed fit")
    names = [tuple(k) for k in info["columns"]]
    selected = {
        k: restrict(names, t) for k, t in info["cases"].items() if "weights" in t
    }
    if not selected:
        raise ValueError("No fit to replay")
    with TemporaryDirectory(dir=out.parent) as temp:
        file = Path(temp) / "restricted.json"
        save(file, dict(inputs=info["inputs"], columns=names[:570]))
        probe.gt.study(source, extra, file, out, selected=selected)
    report = json.loads(out.read_bytes())
    del report["screen"]
    report.update(
        stress=sha(stress), holdout=sha(__file__), probe=sha(probe.__file__), points={}
    )
    for e in [st.E, *energies]:
        for n in st.gp.fm.BOTH:
            if e != st.E and not all(
                st.gd.expected(beam, n, e, j).exists() for j in range(113)
            ):
                continue
            t = probe.point(beam, source, n, e, report)
            report["points"][f"{n}-{e}"] = t
            for key, r in t["results"].items():
                if e == st.E:
                    z = np.array(
                        [
                            r["signed"][j] - v
                            for (u, m, j), v in zip(
                                names, info["cases"][key]["full_signed"], strict=True
                            )
                            if u == e and n == m
                        ]
                    )
                    if (
                        len(z) != 64
                        or r["priority"]["passes"] != 64
                        or max(abs(z)) >= 2e-7
                    ):
                        raise ArithmeticError("Fresh replay lost fitted readings")
                    t["change"] = max(abs(z))
                print(
                    n,
                    e,
                    key,
                    r["priority"]["passes"],
                    r["prediction"][68],
                    r["prediction"][63],
                    flush=True,
                )
    save(out, jsonable(report))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "stress", "beam", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("energies", type=float, nargs="*")
    study(**vars(p.parse_args()))
