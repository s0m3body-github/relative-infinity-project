"""Both whole p refinements in one test. Keep the two-p spaces reserved."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from copy import copy
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import coherence_extended as c
from .data import save, sha
from .g_return import jsonable

ci = c.ci
d = ci.d
tp = ci.tp
lib = c.lib
ATOM = (34, "p1", 54.4)


def select(stage):
    cols, j = ci.select(stage, True)
    return cols + [("p1", 34, i, tp.fs.km.ROWS[i]) for i in ci.PICK], j + list(
        range(974, 1038)
    )


def detector(full):
    n, k, e = ATOM
    packets, run = d.p.enlarged(full, n, k, e)
    beam = copy(tp.st.law.inv.beam(tp.st.law.donors.INPUT, str(n), 16))
    det = copy(beam.det)
    direct = d.fa.Direct(n, e, packets, beam, run)
    det.base, det.speed = direct.base, direct.speed
    beam.initial = dict(beam.initial, two_p=direct.total[-1])
    v = SimpleNamespace(
        packets=packets,
        d=det,
        beam=beam,
        e=e,
        mapping={j: [] for j in packets},
        integral={j: [] for j in packets},
    )
    for j, key, h, col in direct.modes:
        if h:
            v.mapping[j].append((key, ci.block(h, col)))
    for j, key, old, w in direct.parts:
        v.integral[j].append((key, old[-1], w * d.ds.WEIGHT))
    return v


def study(source, nodes, full, first, verified, forecast, out):
    info = json.loads(verified.read_bytes())
    ref = json.loads(forecast.read_bytes())
    prev = first / "extended.json"
    old = json.loads(prev.read_bytes())
    if (
        old["code"] != sha(c.__file__)
        or info["score"] != sha(prev)
        or ref["verified"] != sha(verified)
    ):
        raise ValueError("Wrong baseline")
    waves = [sha(d.p.full.path(full, *ATOM, j)) for j in range(113)]
    if ref["inputs"] != waves:
        raise ValueError("Wrong atom")
    libfile = nodes / "library.json"
    if old["library"] != sha(libfile):
        raise ValueError("Wrong library")
    baseline = json.loads(libfile.read_bytes())
    before = ci.s.digest(
        {k: old[k] for k in ("code", "detector", "law", "library", "compare", "waves")}
    )
    det = detector(full)
    record = dict(
        code=sha(__file__),
        detector=sha(ci.__file__),
        law=sha(ci.cr.tr.__file__),
        first=sha(prev),
        verified=sha(verified),
        forecast=sha(forecast),
        waves=waves,
    )
    signature = ci.s.digest(record)
    digest = hashlib.sha256()
    parts = []
    numbers = []
    worst = 0.0
    out.mkdir(exist_ok=True, parents=True)
    for i in range(320):
        path = nodes / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        fit = source / path.name
        dest = out / path.name
        with np.load(fit, allow_pickle=False) as rec:
            rates = rec["rate"]
        laws = lib.active(i, rates)
        with np.load(path, allow_pickle=False) as rec:
            if str(rec["fit"]) != sha(fit):
                raise ValueError("Wrong fit")
            np.testing.assert_array_equal(laws, rec["laws"])
            data = rec["data"]
        if not dest.exists():
            v, err = c.column(det, i, laws, rates[laws])
            temp = dest.with_suffix(".tmp.npz")
            np.savez(
                temp, data=v, defect=err, signature=signature, fit=sha(fit), laws=laws
            )
            temp.replace(dest)
        for file, sign in ((first / path.name, before), (dest, signature)):
            with np.load(file, allow_pickle=False) as rec:
                if str(rec["signature"]) != sign or str(rec["fit"]) != sha(fit):
                    raise ValueError("Stale columns")
                np.testing.assert_array_equal(laws, rec["laws"])
                v = rec["data"]
                if (
                    v.shape != (2, 5, len(laws), 64, 2)
                    or not np.isfinite(v).all()
                    or np.any(v[..., 1] <= 0)
                    or not float(rec["defect"]) < 1.0e-8
                ):
                    raise ArithmeticError("Invalid counts")
                data = c.join(data, v)
                worst = max(worst, float(rec["defect"]))
        parts.append(data)
        numbers.append(i * 192 + laws)
        if i % 20 == 19:
            print(i + 1, 320, flush=True)
    if digest.hexdigest() != baseline["digest"]:
        raise ValueError("Changed library")
    ids = lib.ids(np.concatenate(numbers))
    x = np.concatenate(parts, axis=2).reshape(2, len(ids), 1038, 2)
    del parts
    if len(ids) != 58860 or not np.all(np.diff(ids) > 0):
        raise ValueError("Unexpected columns")
    names = np.r_[ids, ids + lib.OFFSET]
    y = x.reshape(-1, 1038, 2)
    cols, _ = select("both")
    record.update(defect=worst, replay={}, cases={}, columns=[v[:3] for v in cols])
    for key in ("cell", "mixed"):
        z = tp.errors(
            c.cs.r.project(y, names, old["cases"][key]["both"]["weights"]), cols
        )
        want = np.r_[
            info["cases"][key]["signed"],
            np.array(ref["results"][key]["signed"])[ci.PICK],
        ]
        np.testing.assert_allclose(z, want, atol=2.0e-7, rtol=0.0)
        record["replay"][key] = max(abs(z - want))
    for label, q, table in (("cell", ids + lib.OFFSET, x[1]), ("mixed", names, y)):
        tests = record["cases"][label] = {}
        for mode in c.stages(label):
            cols, pick = select(mode)
            start = c.cs.pr.seed(cols) + [
                j for j, t in enumerate(cols) if t[0] in (16.5, 30)
            ]
            t = tests[mode] = c.cs.pr.price(table[:, pick], cols, q, start)
            if "weights" in t:
                t["transfer"] = tp.errors(
                    c.cs.r.project(y, names, t["weights"]), select("both")[0]
                )
            print(label, mode, t.get("maximum"), len(t.get("weights", [])), flush=True)
            save(out / "orbitals.json", jsonable(record))
            if "weights" in t:
                break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "nodes", "full", "first", "verified", "forecast", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
