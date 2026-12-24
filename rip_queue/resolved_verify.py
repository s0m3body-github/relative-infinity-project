"""Dense replay of the two spin-constrained mixtures through all archived detectors."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import resolved_audit as ra
from . import resolved_joint as rj
from .data import save, sha
from .g_return import jsonable

da = ra.da
ds = ra.ds
rp = ra.rp
pool = ra.pool


def cross(v, w):
    x = np.r_[v["pair"], v["asymmetry"]]
    y = np.r_[w["pair"], w["asymmetry"]]
    np.testing.assert_allclose(x, y, rtol=0.0, atol=2e-9)
    return abs(x - y).max()


def study(nodes, extra, audit, spin, out):
    info = json.loads(spin.read_bytes())
    original = json.loads(audit.read_bytes())
    if (
        info["code"] != sha(rj.__file__)
        or original["code"] != sha(ra.__file__)
        or info["joint"] != original["joint"]
    ):
        raise ValueError("Changed inputs")
    model = ds.sw.Model(ds.sw.LOCAL)
    keys = ("resolved-angles-both", "all-both")
    cases = {name: info["examples"][name] for name in keys}
    inputs = original["inputs"]
    specs = {}
    for case in cases.values():
        for i, w in case["weights"]:
            k, law = divmod(i, len(rp.IDS))
            with np.load(nodes / f"{k:03d}.npz") as r:
                specs[i] = (k, law, r["rate"][law])
    runs = {i: {} for i in specs}
    errors = dict(flux=0.0, integral=0.0, elastic=0.0, counts=0.0, spin=0.0)
    for key in [
        *model.beams,
        *[(n, u) for n in (34, 36) for h in ra.WIDTHS for u in (-h, h)],
    ]:
        off = isinstance(key, tuple)
        if off:
            n, u = key
            e = round(54.4 + u, 3)
            det = model.beams[f"{n}-54.4"][-1]
            raw = ds.sw.LOCAL.parent / "beam"
            if inputs[f"raw-{n}-{e:g}"] != [
                sha(raw / f"n{n}-r40" / f"{e:g}-{j}.json") for j in range(113)
            ]:
                raise ValueError("Changed beam")
            run = pool.ab.orbital_shape.raw_target(n, e, raw)
        else:
            n, e, _, det = model.beams[key]
            if det is not None:
                run = det.run
        packets = pool.pb.packets(extra if off else ds.sw.LOCAL, extra, n, e, pool.WIDE)
        for j in packets:
            p = (
                extra if off or j not in da.ar.laws.SECTORS else ds.sw.LOCAL
            ) / da.ar.a.name(n, e, j)
            if inputs[p.name] != sha(p):
                raise ValueError("Changed packet")
        if det is not None:
            direct = pool.Readout(n, e, run, packets, det.det)
        for i, args in specs.items():
            change, err = ra.scatter(packets, *args)
            errors["flux"] = max(errors["flux"], err)
            if det is None:
                if key == "36-147":
                    comp = da.spin_comparison(
                        e, packets, change, model.ions[key], model.data["fletcher"]
                    )
                    t = dict(sensitivity=comp, **comp["increment"])
                else:
                    t = da.ar.fletcher(
                        e, packets, change, model.ions[key], model.data["fletcher"]
                    )
            else:
                q = direct.counts(change)
                t = dict(counts=q, prediction=q[:, 0] / q[:, 1])
                if e == 54.4 and n != 12:
                    t["third"] = da.ar.third_shell(n, packets, change)
                errors["integral"] = max(errors["integral"], direct.spread)
            runs[i][key] = t
        print(key, flush=True)
    results = {}
    for name, c in cases.items():
        mix = c["weights"]
        angular = np.array(c["angular"])
        other = np.array(c["other"])
        labels = [(54.4, n, k) for n in (34, 36) for k in range(106)] + [
            v[:3] for v in ra.rt.controls()
        ]
        rows = [
            *angular[0, 0],
            *angular[0, 1],
            *np.column_stack((other, np.ones_like(other))),
        ]
        result = ra.transfer.transfer(
            model.rows,
            model.data["fletcher"],
            mix,
            runs,
            {"original_counts": rows},
            labels,
        )
        for key, z in c["spin"].items():
            t = result["bracket"] if key == "34-width" else result["beams"][key]
            errors["spin"] = max(errors["spin"], cross(t, z))
        for j, n in enumerate((34, 36)):
            y = np.array(result["beams"][f"{n}-100"]["prediction"][25:])
            errors["elastic"] = max(errors["elastic"], abs(y - c["elastic"][j]).max())
            np.testing.assert_allclose(y, c["elastic"][j], atol=2e-9, rtol=0.0)
            center = result["beams"][f"{n}-54.4"]["counts"]
            for k, width in enumerate(ra.WIDTHS, 1):
                a, b = [
                    ra.transfer.combine(
                        mix, {i: runs[i][n, d] for i, w in mix}, "counts"
                    )
                    for d in (-width, width)
                ]
                z = da.ea.fold(a, center, b)
                errors["counts"] = max(
                    errors["counts"],
                    abs(z - angular[k, j]).max(),
                    abs(center - angular[0, j]).max(),
                )
                np.testing.assert_allclose(z, angular[k, j], atol=2e-9, rtol=0.0)
                result["widths"][f"{n}-{width:g}"] = dict(
                    left=a, right=b, folded=da.ea.read(model.rows["54.4"], z)
                )
        results[name] = result
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                audit=sha(audit),
                spin=sha(spin),
                specs={str(i): v for i, v in specs.items()},
                errors=errors,
                results=results,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "extra", "audit", "spin", "out"):
        parser.add_argument(name, type=Path)
    study(**vars(parser.parse_args()))
