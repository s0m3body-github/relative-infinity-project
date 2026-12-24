"""Fresh energy scan, including a diagnostic holding just one 2p phase fixed."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import geometry_line as gl
from . import geometry_detector as gd
from .data import save, sha
from .g_return import jsonable


def power(b, change):
    return np.vdot(change, change).real / (4 * np.vdot(b, b).real)


def isolate(folder, packets, source, record, scan):
    n, e = record["n"], record["energy"]
    raw = gd.assemble(folder, n, e, packets)
    original = SimpleNamespace(
        det=gl.gp.fm.rb.ks.law.inv.beam(gl.gp.fm.rb.ks.law.donors.INPUT, str(n), 16).det
    )
    d = gd.fa.Direct(n, e, packets, original, raw)
    with np.load(source / "203.npz", allow_pickle=False) as rec:
        rate = rec["rate"][96]
    change, release, err = gd.fa.scatter(packets, 203, 96, rate, 0.0, -1 / 256)
    direct = d.counts(change, release)
    np.testing.assert_allclose(direct, record["short"]["counts"], rtol=0.0, atol=2e-9)
    rows = []
    for j, w in packets.items():
        ix = np.flatnonzero(w["labels"][:, 0] == w["visible"][2])
        gap = w["orbitals"][w["visible"][2], 2] - w["orbitals"][0, 2]
        port = w["outgoing"] @ gl.ds.es.port(gl.rp.SHAPES[203], j)
        for s in (0, 1):
            load = rate * np.vdot(port[s], port[s]).real / 8
            alpha = load / (2 + load)
            r = 1 / (1 + load)
            b = w["start"][s, ix]
            v = change[j][0, s, ix]

            def scalar(energy):
                z = np.exp(2j * gl.phase(energy, gap, gl.SHORT))
                return -(1 - r) * (1 + z) / (1 - r * z) * b

            np.testing.assert_allclose(v, scalar(e), atol=2e-10, rtol=0.0)
            power2 = power(b, v)
            np.testing.assert_allclose(
                power2,
                gl.intensity(alpha, gl.phase(e, gap, gl.SHORT)),
                atol=1e-8,
                rtol=0.0,
            )
            left, right = gl.half(gap, gl.SHORT, alpha)
            rows.append(
                dict(
                    j=j,
                    spin=s,
                    alpha=alpha,
                    width_meV=1000 * (right - left),
                    power=power2,
                )
            )
            change[j][0, s, ix] = scalar(54.4)
    fixed = d.counts(change, release)
    full = np.array(record["frozen"]["counts"])
    adjusted = full + record["short"]["weight"] * (fixed - direct)
    if np.min(adjusted[:, 1]) <= 0:
        raise ArithmeticError("Invalid denominators")
    impact = full[:, 0] / full[:, 1] - adjusted[:, 0] / adjusted[:, 1]
    ix = np.flatnonzero(np.isclose(scan["energies"], e, atol=1e-12, rtol=0)).item()
    a = scan["targets"][str(n)]["results"]["all"]
    count = np.asarray(a["counts"][ix])
    return dict(
        sectors=rows,
        defect=err,
        held=adjusted,
        impact=impact,
        phase=count[:, 0] / count[:, 1],
        phase_passes=a["passes"][ix],
    )


def study(folder, source, line, out, energies):
    scan = json.loads(line.read_bytes())
    if scan["code"] != sha(gl.__file__) or scan["source"] != sha(gl.gp.ROOT):
        raise ValueError("Phase forecast changed")
    result = dict(
        code=sha(__file__),
        line=sha(line),
        beam=sha(gd.gb.__file__),
        rows=scan["rows"],
        points={},
    )
    for e in energies:
        for n in gl.gp.fm.BOTH:
            rec = gd.detector(folder, folder, source, n, e)
            if any(scan["fits"][key] != digest for key, digest in rec["rates"].items()):
                raise ValueError("Calibration changed")
            packets = gd.fa.pool.pb.packets(folder, folder, n, e, range(1, 17))
            t = isolate(folder, packets, source, rec, scan)
            result["points"][f"{n}-{e}"] = dict(direct=rec, **t)
            f = rec["frozen"]
            print(
                n,
                e,
                f["priority"]["passes"],
                f["prediction"][68],
                t["phase"][scan["rows"].index(68)],
                t["impact"][68],
                flush=True,
            )
    save(out, jsonable(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "source", "line", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("energies", type=float, nargs="+")
    study(**vars(parser.parse_args()))
