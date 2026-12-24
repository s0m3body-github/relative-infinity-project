"""Reconstruct the 104 distinct events used by the frozen examples."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_panel as p
from .data import save, sha
from .g_return import jsonable

ROOT = p.ROOT
fr, snap, st = p.fr, p.snap, p.st


def entries():
    return dict(
        sorted(
            {
                i: (g, args)
                for t in snap.original().values()
                for i, w, g, args in t["events"]
            }.items()
        )
    )


def study():
    folder = ROOT / "library"
    folder.mkdir(exist_ok=True)
    file = folder / "index.json"
    cat = entries()
    summary = jsonable(
        dict(
            events=list(cat.items()), code=sha(__file__), source=p.identity(p.events())
        )
    )
    out = snap.read(file) if file.exists() else dict(identity=summary, files={})
    if out["identity"] != summary:
        raise ValueError("Changed inputs")
    previous = snap.read(ROOT / "offsets.json")["tests"]
    cases = snap.original()
    lookup = list(cat)
    mix = {
        k: [(lookup.index(i), w) for i, w, *_ in t["events"]] for k, t in cases.items()
    }
    for key, r in p.panels(st.p.ds.sw.Model(st.h.LIVE)):
        path = folder / (key + ".npz")
        if key in out["files"] and sha(path) == out["files"][key]:
            continue
        d = r.d
        third = []
        y = []
        for i, event in cat.items():
            z, rel = fr.scatter(r.waves, event)
            if d is None:
                y.append(fr.fa.pair(r.model, r.key, r.waves, z, rel))
            else:
                y.append(d.counts(z, rel))
                if key in ("34", "36"):
                    third.append(
                        fr.fa.ar.third_shell(d.n, r.waves, z)["prediction"]
                        + fr.fa.released_third(d.n, r.waves, rel)
                    )
        y = np.array(y)
        for k, mixk in mix.items():
            if key in previous[k]:
                np.testing.assert_allclose(
                    sum(w * y[i] for i, w in mixk),
                    previous[k][key]["counts"],
                    rtol=0.0,
                    atol=2.0e-10,
                )
        np.savez_compressed(path, counts=y, third=np.array(third))
        out["files"][key] = sha(path)
        save(file, out)
        print(key, flush=True)


if __name__ == "__main__":
    study()
