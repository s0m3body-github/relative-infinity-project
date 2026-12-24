"""Minimum Williams point weights on a fixed sixteen-entry timing sample."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_bounds as cb, finite_crossing as old
from .data import save, sha
from .g_return import jsonable

ROOT = cb.ROOT


def study():
    archive = cb.tx.Archive()
    data, cat, ranges, docs = cb.fj.inputs()
    take = np.flatnonzero(cb.allowed(ranges, archive, "pulse"))
    use = cb.fj.extract(data, take)
    del data
    ix = [archive.index.index(i) for i in archive.point]
    target = np.searchsorted(take, archive.point)
    np.testing.assert_array_equal(take[target], archive.point)
    prior = ROOT / "bounds.json"
    seeds = cb.off.snap.read(prior)["tests"]
    groups = dict(
        point=archive.point, crossing=[i for i in archive.point if old.crosses(*cat[i])]
    )
    report = dict(
        code=sha(__file__),
        docs=docs,
        files=archive.files,
        prior=sha(prior),
        groups=groups,
        tests={},
    )
    for step, width in enumerate(cb.p.WIDTHS[:3]):
        small = archive.panel(step)
        for k in use:
            for a, x in zip(use[k], small[k]):
                if a is not None and a.size:
                    a[target] = x[ix]
        nominal = {k: use[k] for k in cb.tx.MAIN}
        labels, a, b = cb.tj.system(nominal)
        cb.pref.replace(labels, a, nominal, "williams")
        assert len(labels) == 1900
        seed = (
            archive.index
            if not step
            else [i for i, w in seeds[f"pulse/{width}/williams/950"]["trial"]]
        )
        ids = np.searchsorted(take, seed)
        np.testing.assert_array_equal(take[ids], seed)
        for key, group in groups.items():
            t = cb.search.paths.minimum(
                nominal, labels, a, b, ids, np.searchsorted(take, group), "williams"
            )
            t["trial"] = [(int(take[i]), w) for i, w in t["trial"]]
            report["tests"][f"{width}/{key}"] = t
            print(width, key, t["lower"], t["estimate"], t["scale"], flush=True)
            save(ROOT / "crossing.json", jsonable(report))
        del a


if __name__ == "__main__":
    study()
