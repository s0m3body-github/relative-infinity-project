"""Can the detector identify two different propagation phases at complete exchange?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import kinetic_mixture as km
from .data import save, sha
from .g_return import jsonable

kp = km.kp
ds = kp.ds


def common(phi, radii):
    return phi.sum(axis=-1, keepdims=True) * radii / np.sum(radii)


def strength(rates, pair, law):
    return rates[pair * len(ds.IDS) + law]


def test(nodes, counts, extra, panel, out):
    info, ids, a, ctrl, rate, rms, trained = km.load(nodes, counts, extra)
    report = json.loads(panel.read_bytes())
    if report["digest"] != info["digest"] or report["code"] != info["code"]:
        raise ValueError("Library changed")
    result = {"panel": sha(panel), "code": sha(__file__), "families": {}}
    mask = ds.MIX[ids % 576]
    kind = kp.KIND[ids % 576]
    keep = ((trained[0, ids, :, 14] == 25) & (trained[0, ids, :, 15] == 28)).all(axis=1)
    for name, pick in (
        ("independent", mask == 0),
        ("complete", mask == 3),
        ("partial", (mask != 3) & (mask != 0)),
    ):
        ii = (kind >= 2) & keep & pick
        y = a[ii, ..., 0] / a[ii, ..., 1]
        errors = abs(ds.et.signed(km.ROWS, y))
        good = (errors[..., 15] <= 1).all(axis=(1, 2))
        passes = (errors[..., km.ALL] <= 1).sum(axis=-1)
        loss = errors[..., km.ALL].max(axis=(1, 2, 3))
        best = np.lexsort((loss, -passes.min(axis=(1, 2)), ~good))[0]
        result["families"][name] = dict(
            size=sum(ii),
            best=ids[ii][best],
            passes=passes[best],
            raw=passes.min(axis=(1, 2)).max(),
            backward=sum((errors[..., 68] <= 1).all(axis=(1, 2)) & good),
            forward=sum((errors[..., 96] <= 1).all(axis=(1, 2)) & good),
        )
    index = int(report["robust"]["split"]["winner"])
    pair, law = divmod(index, len(ds.IDS))
    if ds.MIX[law] != 3:
        raise ValueError("Complete exchange required")
    result.update(winner=index, strength=strength(rate, pair, law), examples={})
    shape = ds.dl.PAIRS[pair]
    radii = np.array([v.radius for v in shape])
    for n in (34, 36):
        for u in (0.0, -0.01, 0.01, -0.025, 0.025, -0.05, 0.05):
            e = round(54.4 + u, 3)
            d = (
                km.ks.Offset(extra, n, e)
                if u
                else ds.et.search.Detector(ds.sw.LOCAL, extra, n, e)
            )
            t = kp.Profile(d, shape)
            ix = np.array([law])
            k = np.array([result["strength"]])
            phi = t.phi[ix]
            alt = common(phi, radii)
            z = kp.roundtrip(alt, kp.JUNCTION[ix])
            diff = abs(z - t.z[ix]).max()
            expected = t.counts(*t.change(ix, k))[0]
            if not u:
                np.testing.assert_allclose(
                    expected,
                    a[np.searchsorted(ids, index), 0, int(n == 36)],
                    rtol=0.0,
                    atol=2e-10,
                )
            options = {}
            for name in (
                "off",
                "erase",
                "equalized",
                "ground",
                "second",
                "reversed",
                "partial",
                "partial-equalized",
            ):
                mode = name if name in ("off", "erase") else "on"
                if name == "equalized":
                    t.z[ix] = z
                if name in ("ground", "second", "reversed"):
                    h = {"ground": 0, "second": 1, "reversed": 4}[name]
                    t.z[ix] = t.z[ix + 36 * (h - kp.KIND[law])]
                if name.startswith("partial"):
                    t.z[ix] = kp.roundtrip(
                        alt if name.endswith("equalized") else phi,
                        ds.dl.junction(np.array([np.pi / 4]), 1),
                    )
                q = t.counts(*t.change(ix, k, mode))[0]
                if name == "equalized":
                    np.testing.assert_allclose(q, expected, rtol=0.0, atol=2e-10)
                options[name] = dict(max_count_error=abs(q - expected).max(), counts=q)
            if not u and options["off"]["max_count_error"] < 1e-5:
                raise ArithmeticError("Control indistinguishable from no exchange")
            result["examples"][f"{n}-{e:g}"] = dict(
                counts=expected,
                phase=phi[0, 0, 0],
                common=alt[0, 0, 0],
                defect=diff,
                controls=options,
            )
    save(out, jsonable(result))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "counts", "extra", "panel", "out"):
        p.add_argument(name, type=Path)
    test(**vars(p.parse_args()))
