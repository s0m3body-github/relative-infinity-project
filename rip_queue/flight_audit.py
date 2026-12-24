"""Reconstruct selected finite-return event distributions directly in the orbital basis."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import flight_trials as ft
from . import resolved_audit as ra
from .data import save, sha
from .g_return import jsonable

fs = ft.fs
fm = fs.fm
rp = fs.rp
ds = fs.ds
pool = ra.pool
ar = ds.sw.ar
readout = ar.f.readout


def scatter(packets, i, law, rate, time, spread):
    """Solve (I-RZ)l=Tb in each sector. Rebuild the phases from the raw orbital table."""
    shape = rp.SHAPES[i]
    separate, local, arc, negative, mode, spin = rp.LAWS[law]
    length = shape.radius * (np.pi if arc else 1.0)
    length *= 1 + spread
    changes = {}
    release = {}
    defect = 0.0
    for j, w in packets.items():
        b = w["start"]
        raw = w["outgoing"] @ ds.es.port(shape, j)
        idx, ell = w["labels"].T
        energy = w["orbitals"][:, 2]
        k = float(w["energy"]) / ds.es.HARTREE + energy[0] - energy[idx]
        p = np.sqrt(2 * k + (k / ds.es.C) ** 2)
        delta = np.zeros_like(b)
        release[j] = np.zeros_like(b.real)
        q = (
            np.exp(-length * (1 + k / ds.es.C**2) / (2 * p * time))
            if time
            else np.ones_like(p)
        )
        for s in (0, 1):
            power = abs(raw[s]) ** 2
            total = power.sum()
            if total <= 1e-20 or not rate or not ds.es.SPINS[spin][s]:
                continue
            u = np.sqrt(power / total)
            if mode == 2:
                u *= (-1.0) ** ((w["orbitals"][idx, 0] + ell - j) / 2)
            v = np.eye(len(p))
            if mode:
                v -= 2 * np.outer(u, u)
            phi = length * (
                p if separate else np.full_like(p, np.average(p, weights=power))
            )
            if mode == 3:
                phi -= np.angle(raw[s])
            d = q * np.exp(1j * phi)
            z = (-1) ** negative * d[:, None] * v * d[None, :]
            load = rate / 8 * (power if local else np.full_like(p, total))
            r = 1 / (1 + load)
            t = np.sqrt(load * (2 + load)) * r
            inside = np.linalg.solve(np.eye(len(p)) - r[:, None] * z, t * b[s])
            far = v @ (d * inside)
            release[j][s] = (1 - q * q) * (abs(inside) ** 2 + abs(far) ** 2)
            delta[s] = (r - 1) * b[s] - t * (z @ inside)
        defect = max(
            defect, np.max(abs((abs(b + delta) ** 2 + release[j]).sum(axis=1) - 1))
        )
        changes[j] = delta[None]
    if not defect < 1e-8:
        raise ArithmeticError("Unbalanced direct prediction")
    return changes, release, defect


def records(index):
    family, i = divmod(index, fs.STRIDE)
    if family < 5:
        return [(i, (0, *fm.TIMES)[family], 0.0, 1.0)]
    spread = fm.SPREAD[family - 5]
    return [(i, 0, x, w) for x, w in ((-spread, 0.25), (0.0, 0.5), (spread, 0.25))]


def amplitudes(ki, k, j, ell, l, angles):
    """Output projection, built independently of the sweep mapping."""
    radial = np.sqrt(np.pi * (2 * j + 1)) / (1j * np.sqrt(ki * k)) * 1j ** (j - ell)
    return np.array(
        [
            [
                radial
                * readout.cg(l, m, ell, -m, j)
                * readout.harmonic(ell, -m, np.cos(np.radians(a)))
                for m in range(l + 1)
            ]
            for a in angles
        ]
    )


class Direct:
    def __init__(self, n, e, packets, original, run):
        d = self.det = original.det
        self.n = n
        self.e = e
        self.run = run
        self.normal = abs(e - 54.4) < 0.3
        self.ki = np.sqrt(2 * e / ds.es.HARTREE)
        self.packets = packets
        table = [readout.amplitudes(run, e, a) for a in d.angles]
        self.base = np.array([[z for v, z in row] for row in table])
        self.speed = np.array([[v for v, z in row] for row in table])
        self.modes = []
        self.parts = []
        if self.normal:
            self.projection = [
                pool.ab.radial_supply.project(run, m, e) for m in (224, 320)
            ]
            self.total = np.array(
                [
                    pool.ab.radial_supply.counts(run, t, e)[0]["two_p"]
                    for t in self.projection
                ]
            )
            self.shape = [d.angles.index(a) for a in pool.ab.t.inv.shapes()[0]]
        for j, w in packets.items():
            idx = {tuple(pair): k for k, pair in enumerate(w["labels"])}
            for target, ell, s, t, first in run["partials"][str(float(e))][str(j)][
                "columns"
            ]:
                k = idx[w["visible"][target], ell]
                old = np.array([complex(*s), complex(*t)])
                np.testing.assert_allclose(
                    w["start"][:, k], old + int(target == 0), rtol=0.0, atol=1e-8
                )
                l = int(target == 2)
                col = amplitudes(
                    self.ki, self.ki * self.speed[0, target], j, ell, l, d.angles
                )
                self.modes.append((j, k, target, col))
                if self.normal and l == 1:
                    shifts = []
                    for proj in self.projection:
                        z = [
                            complex(r, i)
                            for a, b, r, i in proj["projected"][str(j)]
                            if (a, b) == (2, ell)
                        ]
                        shifts.append(old + z[0] - 1j * first)
                    self.parts.append(
                        (j, k, np.array(shifts), np.pi * (2 * j + 1) / self.ki**2)
                    )
        self.spread = 0.0

    def counts(self, delta, release):
        amp = self.base.copy()
        inc = np.zeros(amp.shape[:2])
        cross = np.zeros(len(amp), complex)
        for j, k, h, col in self.modes:
            terms = slice(h, h + col.shape[1])
            amp[:, terms] += col[..., None] * delta[j][0, :, k]
            var = release[j][:, k] @ ds.WEIGHT
            inc[:, terms] += var * abs(col) ** 2
            if h == 2:
                cross += var * col[:, 1] * col[:, 0].conj()
        power = (abs(amp) ** 2 @ ds.WEIGHT + inc) * self.speed
        coh = ((amp[:, 3] * amp[:, 2].conj()) @ ds.WEIGHT + cross) * self.speed[:, 3]
        elastic, s, p0, p1 = power.T
        p = p0 + 2 * p1
        z = 2 * p0 - p
        light = 25.72 * p + 2.808 * z
        const = 3 * (25.72 - 0.936)
        one = np.ones_like(p)
        numerator = np.column_stack(
            (
                s + p,
                s,
                p,
                s,
                p0,
                coh.real,
                coh.imag,
                9 * z + 3 * p,
                -2 * const / 6.295 * coh.real,
                14 * const / 18.59 * coh.imag,
                elastic,
            )
        )
        den = np.column_stack((one, one, one, p, p, p, p, light, light, light, one))
        c = np.stack((numerator[self.det.ix], den[self.det.ix]), axis=-1)
        if self.normal:
            total = self.total.copy()
            for j, k, old, weight in self.parts:
                total += weight * (
                    (
                        abs(old + delta[j][0, :, k]) ** 2
                        - abs(old) ** 2
                        + release[j][:, k]
                    )
                    @ ds.WEIGHT
                )
            self.spread = max(self.spread, abs(total[0] - total[1]))
            c = np.vstack(
                (
                    c,
                    np.column_stack(
                        (p[self.shape], np.full(len(self.shape), total[-1]))
                    ),
                    [total[-1], 1.0],
                )
            )
        return c


def pair(model, key, packets, delta, release):
    e = float(key.split("-")[1])
    ion = np.array(model.ions[key]["ion"])
    alternate = ion.copy()
    for j, w in packets.items():
        active = w["orbitals"][w["labels"][:, 0], 2] > 0
        base = (abs(w["start"][:, active]) ** 2).sum(axis=1)
        alternate[j] = (abs(w["start"] + delta[j][0]) ** 2 + release[j])[:, active].sum(
            axis=1
        )
        if key == "36-147":
            ion[j] += alternate[j] - base
        else:
            np.testing.assert_allclose(ion[j], base, atol=1e-8, rtol=0.0)
            ion[j] = alternate[j]
    weight = np.pi * (2 * np.arange(113) + 1) * ds.es.HARTREE / (2 * e)
    return np.stack((weight @ ion, weight @ alternate))


def released_third(n, packets, release):
    d = ar.third_sweep.packets()[str(n)]["direct"]
    rows = ar.third_debit.readings()
    extra = np.zeros(len(rows))
    for j, w in packets.items():
        strength = release[j].T @ ds.WEIGHT * (np.pi * (2 * j + 1) / d["ki"] ** 2)
        for k in np.flatnonzero(strength):
            idx, ell = w["labels"][k]
            if str(idx) not in d["targets"]:
                continue
            l, b = d["targets"][str(idx)]
            tag = f"{l+b+1}{'spd'[l]}"
            for h, r in enumerate(rows):
                if r["orbital"] != tag:
                    continue
                scale = 1.0
                if "angle_deg" in r:
                    z = np.cos(np.radians(r["angle_deg"]))
                    scale = sum(
                        (1 if m == 0 else 2)
                        * abs(
                            readout.cg(l, m, int(ell), -m, j)
                            * readout.harmonic(int(ell), -m, z)
                        )
                        ** 2
                        for m in range(l + 1)
                    )
                extra[h] += scale * strength[k]
    return extra


def audit(source, extra, panel, origin, stability, conflict, out):
    base = json.loads(panel.read_bytes())
    second = json.loads(origin.read_bytes())
    if second["panel"] != sha(panel) or base["inputs"] != fm.stamp(ds.sw.LOCAL, extra):
        raise ValueError("Different sources")
    selection = {k: second["cases"][k] for k in ("length-256", "small", "hybrid-width")}
    wider = json.loads(stability.read_bytes())
    if wider["origin"] != sha(origin):
        raise ValueError("Different fits")
    selection.update({k: wider["cases"][k] for k in ("spread-width", "hybrid-small")})
    comparison = json.loads(conflict.read_bytes())
    if comparison["stability"] != sha(stability):
        raise ValueError("Different comparisons")
    selection["coherent-442"] = comparison["coherent"]["all"]
    selection["plus-full"] = base["cases"]["plus-full"]
    selection["time-8192"] = dict(
        weights=[(k + fs.STRIDE, w) for k, w in fs.frozen()["resolved-angles-both"]],
        details=base["frozen"]["resolved-angles-both"]["time-8192"],
    )
    spec = {}
    choices = {}
    for name, t in selection.items():
        expanded = {}
        for index, w in t["weights"]:
            for i, tau, x, weight in records(index):
                shape, law = divmod(i, len(rp.IDS))
                with np.load(source / f"{shape:03d}.npz", allow_pickle=False) as rec:
                    rate = rec["rate"][law]
                args = (shape, law, rate, tau, x)
                k = spec.setdefault(args, len(spec))
                expanded[k] = expanded.get(k, 0.0) + weight * w
        choices[name] = list(expanded.items())
    runs = {i: {} for i in spec.values()}
    errors = dict(
        defect=0.0, integral=0.0, counts=0.0, third=0.0, pairs=0.0, offset=0.0
    )
    m = ds.sw.Model(ds.sw.LOCAL)
    hashes = {}
    print("components", len(spec), flush=True)
    for key in [
        *m.beams,
        *[(n, u) for n in fs.BOTH for h in fm.WIDTHS for u in (-h, h)],
    ]:
        off = isinstance(key, tuple)
        if off:
            n, u = key
            e = round(54.4 + u, 3)
            det = m.beams[f"{n}-54.4"][-1]
            run = pool.ab.orbital_shape.raw_target(n, e, ds.sw.LOCAL.parent / "beam")
        else:
            n, e, _, det = m.beams[key]
            if det is not None:
                run = det.run
        packets = pool.pb.packets(extra if off else ds.sw.LOCAL, extra, n, e, pool.WIDE)
        for j in packets:
            path = (
                extra if off or j not in ar.laws.SECTORS else ds.sw.LOCAL
            ) / ar.a.name(n, e, j)
            hashes[path.name] = sha(path)
        if det is not None:
            direct = Direct(n, e, packets, det, run)
        for args, i in spec.items():
            delta, release, defect = scatter(packets, *args)
            errors["defect"] = max(errors["defect"], defect)
            if det is None:
                a, b = pair(m, key, packets, delta, release)
                t = dict(pair=a)
                if key == "36-147":
                    t["sensitivity"] = dict(packet=dict(pair=b))
            else:
                q = direct.counts(delta, release)
                t = dict(counts=q, prediction=q[:, 0] / q[:, 1])
                errors["integral"] = max(errors["integral"], direct.spread)
                if e == 54.4 and n != 12:
                    third = ar.third_shell(n, packets, delta)
                    errors["third"] = max(errors["third"], third["spread"])
                    t["third"] = dict(
                        prediction=third["prediction"]
                        + released_third(n, packets, release)
                    )
            runs[i][key] = t
        print(key, flush=True)
    results = {}

    def compare(field, x, y):
        errors[field] = max(errors[field], abs(np.asarray(x) - y).max())
        np.testing.assert_allclose(x, y, rtol=0.0, atol=2e-9)

    for name, mix in choices.items():
        old = selection[name]["details"]
        angular = np.asarray(old["counts"])
        result = ra.transfer.transfer(
            m.rows, m.data["fletcher"], mix, runs, {"original_counts": []}, []
        )
        b = result["beams"]
        other = np.concatenate([b[f"{n}-{e}"]["prediction"] for n, e in fs.km.OLD])
        compare("counts", other, old["other"])
        pairs = np.stack([b[f"{n}-{e}"]["pair"] for n, e in fm.spin.KEYS])
        compare("pairs", pairs, old["spin_pairs"])
        for j, n in enumerate(fs.BOTH):
            center = b[f"{n}-54.4"]["counts"]
            compare("counts", center, angular[0, j])
            for k, width in enumerate(fm.WIDTHS, 1):
                a, c = [
                    sum(w * runs[i][n, d]["counts"] for i, w in mix)
                    for d in (-width, width)
                ]
                z = ra.da.ea.fold(a, center, c)
                compare("offset", z, angular[k, j])
                result["widths"][f"{n}-{width:g}"] = dict(
                    left=a, right=c, folded=ra.da.ea.read(m.rows["54.4"], z)
                )
        results[name] = result
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                panel=sha(panel),
                origin=sha(origin),
                stability=sha(stability),
                conflict=sha(conflict),
                choices=choices,
                inputs=hashes,
                errors=errors,
                specs=list(spec),
                results=results,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "panel", "origin", "stability", "conflict", "out"):
        parser.add_argument(k, type=Path)
    audit(**vars(parser.parse_args()))
