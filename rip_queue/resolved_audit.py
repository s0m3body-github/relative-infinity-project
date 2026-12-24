"""Dense independent channel solve, archived detectors and fixed-phase controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import resolved_transfer as rt
from . import dual_transfer as transfer
from .data import save, sha
from .g_return import jsonable

km = rt.km
rp = rt.rp
ds = rp.ds
da = transfer.da
pool = da.pool
WIDTHS = rt.rs.rb.WIDTHS


def scatter(packets, i, law, rate, isolate=False):
    """Solve (I-RZ)l=Tb in each sector. Rebuild the phases from the raw orbital table."""
    shape = rp.SHAPES[i]
    separate, local, arc, negative, mode, spin = rp.LAWS[law]
    length = shape.radius * (np.pi if arc else 1.0)
    changes = {}
    defect = 0.0
    for j, w in packets.items():
        b = w["start"]
        raw = w["outgoing"] @ ds.es.port(shape, j)
        idx, ell = w["labels"].T
        energy = w["orbitals"][:, 2]
        k = float(w["energy"]) / ds.es.HARTREE + energy[0] - energy[idx]
        p = np.sqrt(2 * k + (k / ds.es.C) ** 2)
        delta = np.zeros_like(b)
        for s in (0, 1):
            power = abs(raw[s]) ** 2
            total = power.sum()
            if total <= 1e-20 or not rate or not ds.es.SPINS[spin][s]:
                continue
            u = np.sqrt(power / total)
            if mode == 2:
                u *= (-1.0) ** ((w["orbitals"][idx, 0] + ell - j) / 2)
            v = np.eye(len(p))
            if mode and not isolate:
                v -= 2 * np.outer(u, u)
            phi = length * (
                p if separate else np.full_like(p, np.average(p, weights=power))
            )
            if mode == 3:
                phi -= np.angle(raw[s])
            d = np.exp(1j * phi)
            z = (-1) ** negative * d[:, None] * v * d[None, :]
            load = rate / 8 * (power if local else np.full_like(p, total))
            r = 1 / (1 + load)
            t = np.sqrt(load * (2 + load)) * r
            inside = np.linalg.solve(np.eye(len(p)) - r[:, None] * z, t * b[s])
            delta[s] = (r - 1) * b[s] - t * (z @ inside)
        defect = max(defect, np.max(abs((abs(b + delta) ** 2).sum(axis=1) - 1)))
        changes[j] = delta[None]
    if not defect < 1e-8:
        raise ArithmeticError("Unbalanced direct prediction")
    return changes, defect


def audit(nodes, beam, extra, panel, joint, out):
    info, rate, rms, angular, other = rt.rs.load(nodes, beam, extra)
    report = json.loads(panel.read_bytes())
    fit = json.loads(joint.read_bytes())
    if (
        report["digest"] != info["digest"]
        or report["code"] != info["code"]
        or fit["panel"] != sha(panel)
        or fit["code"] != sha(rt.__file__)
    ):
        raise ValueError("Detector inputs have changed")
    m = ds.sw.Model(ds.sw.LOCAL)
    choices = {
        k: fit["cases"][k]["weights"]
        for k in ("resolved-control", "resolved-wide-angles", "resolved-36")
    }
    search = report["search"]
    singles = set(search["resolved"]["forward"])
    for key in ("resolved", "common"):
        singles.update((search[key]["fit"], search[key]["winner"]))
    choices.update({str(i): [(i, 1.0)] for i in sorted(singles)})
    specs = {
        i: (*divmod(i, len(rp.IDS)), rate[i])
        for mix in choices.values()
        for i, w in mix
    }
    expected = {i: (angular[i], other[i]) for i in specs}
    for key in (
        "resolved-control",
        "resolved-wide-angles",
        str(search["resolved"]["forward"][0]),
    ):
        mix = choices[key]
        for mode in ("common", "isolated"):
            control = []
            for i, w in mix:
                shape, law, strength = specs[i]
                parts = list(rp.LAWS[law])
                if mode == "common":
                    parts[0] = 0
                newlaw = rp.LAWS.index(tuple(parts))
                ref = -(i * 2 + 1 + int(mode == "isolated"))
                specs[ref] = (shape, newlaw, strength, mode == "isolated")
                control.append((ref, w))
            choices[key + "-" + mode] = control
    runs = {i: {} for i in specs}
    errors = {"defect": 0.0, "integral": 0.0, "counts": 0.0}
    hashes = {}
    for key in [*m.beams, *[(n, u) for n in (34, 36) for h in WIDTHS for u in (-h, h)]]:
        off = isinstance(key, tuple)
        if off:
            n, u = key
            e = round(54.4 + u, 3)
            det = m.beams[f"{n}-54.4"][-1]
            raw = ds.sw.LOCAL.parent / "beam"
            run = pool.ab.orbital_shape.raw_target(n, e, raw)
            hashes[f"raw-{n}-{e:g}"] = [
                sha(raw / f"n{n}-r40" / f"{e:g}-{j}.json") for j in range(113)
            ]
        else:
            n, e, _, det = m.beams[key]
            if det is not None:
                run = det.run
        packets = pool.pb.packets(extra if off else ds.sw.LOCAL, extra, n, e, pool.WIDE)
        for j in packets:
            p = (
                extra if off or j not in da.ar.laws.SECTORS else ds.sw.LOCAL
            ) / da.ar.a.name(n, e, j)
            hashes[p.name] = sha(p)
        if det is not None:
            direct = pool.Readout(n, e, run, packets, det.det)
        for i, args in specs.items():
            change, defect = scatter(packets, *args)
            errors["defect"] = max(errors["defect"], defect)
            if det is None:
                if key == "36-147":
                    comp = da.spin_comparison(
                        e, packets, change, m.ions[key], m.data["fletcher"]
                    )
                    np.testing.assert_allclose(
                        comp["baseline_change"], 6.624260945e-8, atol=1e-12, rtol=0.0
                    )
                    t = dict(sensitivity=comp, **comp["increment"])
                else:
                    t = da.ar.fletcher(
                        e, packets, change, m.ions[key], m.data["fletcher"]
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
    for name, mix in choices.items():
        verify = all(i >= 0 for i, w in mix)
        # The transfer helper checks the angular counts and the other training and control columns.
        angular = (
            sum(w * expected[i][0] for i, w in mix)
            if verify
            else np.zeros((1, 2, 106, 2))
        )
        other = sum(w * expected[i][1] for i, w in mix) if verify else np.zeros(134)
        rows = [
            *angular[0, 0],
            *angular[0, 1],
            *np.column_stack((other, np.ones_like(other))),
        ]
        labels = [(54.4, n, k) for n in (34, 36) for k in range(106)] + [
            (e, n, k) for n, e in km.OLD for k in range(ds.et.search.SIZES[e])
        ]
        result = transfer.transfer(
            m.rows,
            m.data["fletcher"],
            mix,
            runs,
            {"original_counts": rows},
            labels if verify else [],
        )
        for j, n in enumerate((34, 36)):
            center = result["beams"][f"{n}-54.4"]["counts"]
            for k, width in enumerate(WIDTHS, 1):
                a, c = [
                    transfer.combine(mix, {i: runs[i][n, d] for i, w in mix}, "counts")
                    for d in (-width, width)
                ]
                z = da.ea.fold(a, center, c)
                if verify:
                    errors["counts"] = max(
                        errors["counts"],
                        abs(z - angular[k, j]).max(),
                        abs(center - angular[0, j]).max(),
                    )
                    np.testing.assert_allclose(z, angular[k, j], rtol=0.0, atol=2e-9)
                result["widths"][f"{n}-{width:g}"] = dict(
                    left=a, right=c, folded=da.ea.read(m.rows["54.4"], z)
                )
        results[name] = result
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                original=sha(transfer.__file__),
                panel=sha(panel),
                joint=sha(joint),
                choices=choices,
                inputs=hashes,
                errors=errors,
                specs={str(i): v for i, v in specs.items()},
                results=results,
            )
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "beam", "extra", "panel", "joint", "out"):
        p.add_argument(name, type=Path)
    audit(**vars(p.parse_args()))
