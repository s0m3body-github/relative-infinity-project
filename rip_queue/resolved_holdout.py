"""Fresh energy pairs, frozen component strengths, probabilities and detector."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import resolved_audit as ra
from .data import save, sha
from .g_return import jsonable

ds = ra.ds
rt = ra.rt
rp = ra.rp
pool = ra.pool
ROOT = ds.sw.RECORD.parent
SPIN = ROOT / "hydrogen-resolved-spin.json"
MID = ROOT / "hydrogen-resolved-middle.json"


def freeze(spin_path=SPIN, middle_path=MID):
    spin = json.loads(spin_path.read_bytes())
    middle = json.loads(middle_path.read_bytes())
    if middle["spin"] != sha(spin_path):
        raise ValueError("Changed fit")
    mix = {
        k: spin["examples"][k]["weights"] for k in ("resolved-angles-both", "all-both")
    }
    mix["resolved-medium"] = middle["cases"]["resolved-medium"]["weights"]
    return mix, sorted({i for group in mix.values() for i, w in group})


def study(nodes, beam, extra, out, width, spin_path=SPIN, middle_path=MID):
    if width not in (0.1, 0.2):
        raise ValueError("Select an unused energy pair")
    info, rate, rms, angular, other = rt.rs.load(nodes, beam, extra)
    if info["digest"] != json.loads(spin_path.read_bytes())["digest"]:
        raise ValueError("Changed training data")
    mixes, ids = freeze(spin_path, middle_path)
    raw = ds.sw.LOCAL.parent / "beam"
    model = ds.sw.Model(ds.sw.LOCAL)
    inputs = {}
    result = dict(
        width=width,
        code=sha(__file__),
        middle=sha(middle_path),
        spin=sha(spin_path),
        inputs=inputs,
        defect=0.0,
        integral=0.0,
        delta=0.0,
        cases={},
    )
    for j, n in enumerate((34, 36)):
        sides = []
        for u in (-width, width):
            e = round(54.4 + u, 3)
            d = rt.km.ks.Offset(extra, n, e)
            inputs[f"raw-{n}-{e:g}"] = [
                sha(raw / f"n{n}-r40" / f"{e:g}-{k}.json") for k in range(113)
            ]
            for k in pool.WIDE:
                p = extra / ds.sw.ar.a.name(n, e, k)
                inputs[p.name] = sha(p)
            direct = pool.Readout(
                n, e, d.run, d.packets, model.beams[f"{n}-54.4"][-1].det
            )
            parts = {}
            for i in ids:
                shape, law = divmod(i, len(rp.IDS))
                change, defect = ra.scatter(d.packets, shape, law, rate[i])
                a = direct.counts(change)
                p = rp.Profile(d, rp.SHAPES[shape])
                fast = p.counts(*p.change(np.array([law]), rate[[i]]))[0]
                np.testing.assert_allclose(a, fast, rtol=0.0, atol=2e-9)
                result["defect"] = max(result["defect"], defect)
                result["delta"] = max(result["delta"], abs(a - fast).max())
                result["integral"] = max(result["integral"], direct.spread)
                parts[i] = a
            sides.append(parts)
        for key, mix in mixes.items():
            a, b = (rt.pool(side, mix) for side in sides)
            y = ra.da.ea.fold(a, rt.pool(angular, mix)[0, j], b)
            t = ra.da.ea.read(rt.km.ROWS, y)
            result["cases"][f"{key}-{n}"] = dict(left=a, right=b, folded=t)
            print(key, n, t["priority"]["passes"], t["missed"], flush=True)
    save(out, jsonable(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "beam", "extra", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("width", type=float)
    parser.add_argument("--spin-path", type=Path, default=SPIN)
    parser.add_argument("--middle-path", type=Path, default=MID)
    study(**vars(parser.parse_args()))
