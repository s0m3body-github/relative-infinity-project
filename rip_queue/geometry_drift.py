"""Which paths explain the 0.1 meV change in the reserved hydrogen ratios?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import geometry_attribution as attr
from . import geometry_probe as probe
from .data import save, sha
from .g_return import jsonable

gd = probe.gd


def angles():
    return {i: attr.fs.km.ROWS[i]["angle"] for i in (62, 63, 67, 68)}


def data(beam, source, n, e, record, old):
    for j, digest in old["inputs"].items():
        if sha(gd.expected(beam, n, e, int(j))) != digest:
            raise ValueError("Source sector changed")
    packets = gd.fa.pool.pb.packets(beam, beam, n, e, range(1, 17))
    raw = gd.assemble(beam, n, e, packets)
    original = SimpleNamespace(
        det=gd.gp.fm.rb.ks.law.inv.beam(gd.gp.fm.rb.ks.law.donors.INPUT, str(n), 16).det
    )
    d = gd.fa.Direct(n, e, packets, original, raw)
    arrays = []
    for args in record["specs"]:
        if sha(source / f"{args[0]:03d}.npz") != old["rates"][f"{args[0]:03d}.npz"]:
            raise ValueError("Strength changed")
        delta, release, err = gd.fa.scatter(packets, *args)
        arrays.append(d.counts(delta, release))
    counts = probe.combine(arrays, record["mix"]["extent"])
    np.testing.assert_allclose(
        counts, old["results"]["extent"]["counts"], rtol=0.0, atol=2e-9
    )
    return np.stack(arrays)


def study(beam, source, holdout, out):
    r = json.loads(holdout.read_bytes())
    if r["code"] != sha(probe.gt.__file__) or r["probe"] != sha(probe.__file__):
        raise ValueError("Changed detector")
    idx, w = zip(*r["mix"]["extent"])
    w = np.array(w)
    result = dict(
        code=sha(__file__),
        holdout=sha(holdout),
        specs=[r["specs"][i] for i in idx],
        weights=w,
        targets={},
    )
    for n in (34, 36):
        energies = (54.3944, 54.3943)
        if not all(f"{n}-{e}" in r["points"] for e in energies):
            continue
        a, b = [
            data(beam, source, n, e, r, r["points"][f"{n}-{e}"])[list(idx)]
            for e in energies
        ]
        tests = {}
        for i, angle in angles().items():
            y, terms = attr.split(a[:, i], b[:, i], w)
            k = int(np.argmax(abs(terms)))
            frozen = w @ b[:, i] + w[k] * (a[k, i] - b[k, i])
            tests[str(angle)] = dict(
                y=y,
                terms=terms,
                largest=k,
                gross=abs(terms).sum(),
                held=frozen[0] / frozen[1],
                old=a[:, i],
                new=b[:, i],
            )
            print(
                n,
                angle,
                y,
                terms[k],
                result["specs"][k],
                w[k],
                tests[str(angle)]["held"],
                flush=True,
            )
        result["targets"][str(n)] = tests
    if not result["targets"]:
        raise ValueError("No matching energy pair")
    save(out, jsonable(result))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("beam", "source", "holdout", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
