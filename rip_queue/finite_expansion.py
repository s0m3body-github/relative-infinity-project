"""Decompose the remaining 36 plus two p failures after omitting events 3 and 11."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_sector as sect, two_drift as td
from .data import save, sha
from .g_return import jsonable

fr = sect.fr
st = fr.st
ROOT = fr.ROOT
FOLDER = ROOT / "without"


def study():
    names = ["replay", "transfer", "late"]
    files = [FOLDER / (name + ".json") for name in names]
    replay, fit, extra = (json.loads(path.read_bytes()) for path in files)
    out = dict(code=sha(__file__), sources=[sha(path) for path in files], tests={})
    m = sect.ds.sw.Model(st.h.LIVE)
    d0 = st.detector(m, "36-p2")
    folder = ROOT / "late"
    key = "36-p2-54.3943"
    report = folder / "brain" / (key + ".json")
    if json.loads(report.read_bytes())["inputs"] != [
        sha(f) for f in fr.cr.q.paths(folder / "beam", 36, "p2", 54.3943)
    ]:
        raise ValueError("Changed inputs")
    d1 = sect.detector(m, folder / "beam", 36, "p2", 54.3943)
    idx = sorted({i for c in fit["tests"].values() for i, w in c["mix"]})
    cat = fr.catalog()

    def table(d):
        return np.stack([d.counts(*fr.scatter(d.packets, cat[i])) for i in idx])

    start, finish = table(d0), table(d1)
    for name, c in fit["tests"].items():
        target = extra["tests"][name][key]
        mix = [
            (idx.index(i), w, g, args)
            for i, w, g, args in replay["tests"][name]["events"]
        ]
        out["tests"][name] = res = dict(rows={}, phase={}, whole={})
        for j in st.h.km.ALL:
            r = td.decompose(mix, start[:, j], finish[:, j])
            np.testing.assert_allclose(
                [r["nominal"], r["folded"]],
                [c["scores"]["36-p2"]["prediction"][j], target["prediction"][j]],
                rtol=0.0,
                atol=2.0e-9,
            )
            r["terms"] = [(idx[a], *v) for a, *v in r["terms"]]
            res["rows"][str(j)] = r
            if j in target["missed"]:
                print(name, j, r["difference"], r["terms"][0], flush=True)
        for i, w, g, args in replay["tests"][name]["events"]:
            if g not in ("old", "two"):
                continue
            z, rel = fr.scatter(d1.packets, (g, args))
            table_i = {}
            if g == "old":
                alt = {
                    j: sect.phase(wave, j, args, 54.4) for j, wave in d1.packets.items()
                }
                zz = {j: v[0] for j, v in alt.items()}
                rr = {j: v[1] for j, v in alt.items()}
            else:
                zz, rr = fr.scatter(
                    {j: dict(wave, energy=54.4) for j, wave in d1.packets.items()},
                    (g, args),
                )
            total = d1.counts(zz, rr) - finish[idx.index(i)]
            res["whole"][str(i)] = st.h.read(np.asarray(target["counts"]) + w * total)
            for j in d1.packets:
                a, b = zz[j], rr[j]
                dy = d1.counts({**z, j: a}, {**rel, j: b}) - finish[idx.index(i)]
                t = st.h.read(np.asarray(target["counts"]) + w * dy)
                table_i[str(j)] = dict(
                    merged=t["merged"],
                    missed=t["missed"],
                    prediction=t["prediction"],
                    signed=t["signed"],
                )
            res["phase"][str(i)] = table_i
        for row in target["missed"]:
            value, i, j = max(
                (
                    (t["prediction"][row] - target["prediction"][row], i, j)
                    for i, a in res["phase"].items()
                    for j, t in a.items()
                ),
                key=lambda t: abs(t[0]),
            )
            print(
                name,
                row,
                "phase",
                value,
                i,
                j,
                res["phase"][i][j]["merged"],
                flush=True,
            )
    save(FOLDER / "expansion.json", jsonable(out))


if __name__ == "__main__":
    study()
