"""Insert a complete refined J=13 column into the frozen angular background."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import transit_window as tw
from . import geometry_probe as probe
from .data import save, sha
from .g_return import jsonable

gd = probe.gd
tb = tw.tb
J = tw.J
ROOT = tw.ROOT.parent
FIT = ROOT / "hydrogen-geometry-holdout.json"
CHECK = ROOT / "hydrogen-geometry-compare.json"


def mapping(old, new):
    new_index = {tuple(r): k for k, r in enumerate(new["labels"])}
    result = []
    for i, (a, l) in enumerate(old["labels"]):
        if a in old["visible"]:
            key = (new["visible"][list(old["visible"]).index(a)], l)
            if key not in new_index:
                raise ValueError("Missing observed exit")
            result.append((i, new_index[key]))
    if len(result) != 4:
        raise ValueError("Incomplete low column")
    return result


def study(beam, refine, window, out):
    info = json.loads(window.read_bytes())
    ref = json.loads(CHECK.read_bytes())["points"]
    fit = json.loads(FIT.read_bytes())
    report = dict(
        code=sha(__file__), window=sha(window), fit=sha(FIT), check=sha(CHECK), tests={}
    )
    for n in (34, 36):
        for e in tb.ENERGIES:
            old = ref[f"{n}-{e}"]
            for j, h in old["inputs"].items():
                if sha(gd.expected(beam, n, e, int(j))) != h:
                    raise ValueError("Stale beam")
            packets = gd.fa.pool.pb.packets(beam, beam, n, e, range(1, 17))
            raw = gd.assemble(beam, n, e, packets)
            original = SimpleNamespace(
                det=gd.gp.fm.rb.ks.law.inv.beam(
                    gd.gp.fm.rb.ks.law.donors.INPUT, str(n), 16
                ).det
            )
            d = gd.fa.Direct(n, e, packets, original, raw)
            series = [gd.fa.scatter(packets, *args) for args in fit["specs"]]
            parent = packets[J]
            for label, t in info["tests"].items():
                size, key = label.split("-")
                if int(size) != n:
                    continue
                new = parent
                if key != "base":
                    path = tb.path(refine, n, key, e, J)
                    if sha(path) != t["data"][tb.ENERGIES.index(e)]["source"]:
                        raise ValueError("Stale sector")
                    with np.load(path, allow_pickle=False) as rec:
                        new = dict(rec)
                i0, i1 = map(list, zip(*mapping(parent, new)))

                def project(changes):
                    return gd.fa.ra.da.ea.read(
                        gd.fa.fs.km.ROWS, probe.combine(changes, fit["mix"]["extent"])
                    )

                counts = []
                defect = 0.0
                for (delta, release, err), args in zip(
                    series, fit["specs"], strict=True
                ):
                    z, rel, flux = gd.fa.scatter({J: new}, *args)
                    defect = max(defect, flux, err)
                    if rel[J].any() or release[J].any():
                        raise ValueError("Expected coherent fit")
                    # The detector already contains the old bare column. Replace
                    # the complete low scattering column, including the bare part.
                    value = np.zeros_like(delta[J])
                    value[0][:, i0] = (
                        new["start"][:, i1] + z[J][0][:, i1] - parent["start"][:, i0]
                    )
                    counts.append(d.counts({**delta, J: value}, release))
                result = project(counts)
                if key == "base":
                    np.testing.assert_allclose(
                        result["signed"],
                        old["results"]["extent"]["signed"],
                        rtol=0.0,
                        atol=2e-8,
                    )
                report["tests"].setdefault(label, {})[str(e)] = dict(
                    defect=defect, spread=d.spread, readout=result
                )
                print(
                    label,
                    e,
                    result["priority"]["passes"],
                    *[round(result["prediction"][i], 6) for i in (62, 63, 67, 68)],
                    flush=True,
                )
    save(out, jsonable(report))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("beam", "refine", "window", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
