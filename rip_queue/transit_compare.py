"""Dense comparison on two fitted settings and a third reserved beam on both targets."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_union as u
from . import transit_pool as pool
from .data import save, sha
from .g_return import jsonable

p = u.p
r = pool.r


def target(n, e):
    return [i for i, t in enumerate(u.tp.columns()) if t[:2] == (e, n)]


def study(beam, source, live, score, wide, robust, out):
    base = json.loads(score.read_bytes())
    alt = json.loads(wide.read_bytes())
    hold = json.loads(robust.read_bytes())["holdout"]
    if alt["pool"] != sha(pool.__file__) or alt["robust"] != sha(robust):
        raise ValueError("Pool changed")
    info = dict(
        code=sha(__file__),
        wide=sha(wide),
        score=sha(score),
        robust=sha(robust),
        record=p.fits(source, score),
        points={},
        replay=0.0,
    )
    rec = info["wide_record"] = dict(specs=[], mix={})
    for key, v in alt["cases"].items():
        new = u.expand(source, v["weights"])
        rec["mix"][key] = [
            (k + len(rec["specs"]), w) for k, w in new["mix"]["combined"]
        ]
        rec["specs"].extend(new["specs"])
    for n in (34, 36):
        for e in (*u.tp.ENERGIES, r.NEW):
            name = f"{n}-{e}"
            row = json.loads((live / f"{n}-base-{e}.json").read_bytes())
            saved = row.pop("record")
            expected = jsonable(info["record"])
            # Eigenvalue routines on the two machines differ in final bits.
            for a, b in zip(saved.pop("specs"), expected.pop("specs"), strict=True):
                if a[:4] != b[:4] or not abs(a[-1] - b[-1]) < 2e-14:
                    raise ValueError("Changed path")
            old, new = saved.pop("mix"), expected.pop("mix")
            if old.keys() != new.keys():
                raise ValueError("Missing fit")
            for key in old:
                np.testing.assert_allclose(old[key], new[key], atol=2e-15, rtol=0.0)
            if expected != saved or (
                row["n"],
                row["energy"],
                row["key"],
            ) != (n, e, "base"):
                raise ValueError("Changed forecast")
            if row["inputs"] != {
                str(j): sha(p.gd.expected(beam, n, e, j)) for j in range(113)
            }:
                raise ValueError("Unverified beam")
            row["wide"] = p.point(beam, n, "base", e, rec)
            pick = target(n, e)
            for k, first in (("results", True), ("wide", False)):
                entries = row[k] if first else row[k]["results"]
                for key, v in entries.items():
                    z = np.asarray(v["signed"])[r.ALL]
                    if pick:
                        t = base["cases"][key]["both"] if first else alt["cases"][key]
                        expected = np.asarray(t["full_signed"])[pick]
                    elif first and name in hold:
                        expected = np.asarray(
                            hold[name]["cases"][key]["fixed"]["signed"]
                        )[r.ALL]
                    else:
                        continue
                    info["replay"] = max(info["replay"], max(abs(z - expected)))
                    np.testing.assert_allclose(z, expected, rtol=0.0, atol=2e-7)
            info["points"][name] = row
            print(
                name,
                [
                    (k, v["priority"]["passes"], round(v["prediction"][68], 6))
                    for k, v in row["wide"]["results"].items()
                ],
                flush=True,
            )
    save(out, jsonable(info))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("beam", "source", "live", "score", "wide", "robust", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
