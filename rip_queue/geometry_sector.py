"""Which one sector's response changes the fresh ratios most? Diagnostic only."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import geometry_drift as drift
from .data import save, sha
from .g_return import jsonable

gd = drift.gd


def rule(spec):
    return spec[0] * 192 + spec[1]


def study(beam, holdout, allocation, out):
    r = json.loads(holdout.read_bytes())
    a = json.loads(allocation.read_bytes())
    if a["holdout"] != sha(holdout):
        raise ValueError("Stale allocation")
    info = dict(code=sha(__file__), allocation=sha(allocation), tests={})
    for key, v in a["targets"].items():
        n = int(key)
        k = v["70"]["largest"]
        if not all(t["largest"] == k for t in v.values()):
            raise ValueError("No common dominant path")
        args = a["specs"][k]
        weight = a["weights"][k]
        t = dict(rule=rule(args), spec=args, weight=weight, swaps={})
        changes = []
        for e in (54.3944, 54.3943):
            old = r["points"][f"{n}-{e}"]
            for j, digest in old["inputs"].items():
                if sha(gd.expected(beam, n, e, int(j))) != digest:
                    raise ValueError("Changed sector")
            packets = gd.fa.pool.pb.packets(beam, beam, n, e, range(1, 17))
            z, release, err = gd.fa.scatter(packets, *args)
            changes.append(z)
            if e == 54.3944:
                labels = {j: w["labels"] for j, w in packets.items()}
            else:
                for j, w in packets.items():
                    np.testing.assert_array_equal(labels[j], w["labels"])
        raw = gd.assemble(beam, n, e, packets)
        original = SimpleNamespace(
            det=gd.gp.fm.rb.ks.law.inv.beam(
                gd.gp.fm.rb.ks.law.donors.INPUT, str(n), 16
            ).det
        )
        det = gd.fa.Direct(n, e, packets, original, raw)
        base = det.counts(changes[1], release)
        full = np.array(old["results"]["extent"]["counts"])

        def trial(z):
            y = full + weight * (det.counts(z, release) - base)
            p = gd.fa.ra.da.ea.read(gd.fa.fs.km.ROWS, y)
            return dict(
                ratios=[p["prediction"][i] for i in drift.angles()],
                passes=p["priority"]["passes"],
            )

        for j, w in packets.items():
            previous, now = [c[j] for c in changes]
            diff = abs(now - previous)[0]
            s, m = np.unravel_index(diff.argmax(), diff.shape)
            swap = trial({**changes[1], j: previous})
            swap.update(
                peak=diff.max(),
                spin=int(s),
                label=w["labels"][m],
                visible=w["visible"],
                norm=np.linalg.norm(diff),
            )
            t["swaps"][str(j)] = swap
        j = max(
            t["swaps"], key=lambda i: abs(t["swaps"][i]["ratios"][1] - v["70"]["y"][1])
        )
        t["largest"] = j
        t["all"] = trial(changes[0])
        info["tests"][key] = t
        print(n, j, t["swaps"][j], t["all"])
    save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("beam", "holdout", "allocation", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
