"""Reconstruct the monthly tidal forcing and an approximate GRAIL observation operator."""

import argparse
import csv
from contextlib import closing
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from jplephem.pck import PCK
from jplephem.spk import SPK
from scipy.spatial.transform import Rotation
from .angular import BASIS, norm, sector_matrix
from .extract_tables import write_csv
from .orbits import PHASES, requests

R = 1738000.0
EARTH_GM = 3.98600435507e14
SUN_GM = 1.3271244004127942e20
C = 299792458.0


def harmonics(degree, unit):
    x, y, z = unit.T
    polynomials = BASIS[degree]
    return np.column_stack(
        [
            sum(float(v) * x**i * y**j * z**k for (i, j, k), v in p.items())
            for p in polynomials
        ]
    )


def tide(l, src, mu):
    d = np.linalg.norm(src, axis=1)
    n = src / d[:, None]
    normalization = np.array([float((2 * l + 1) * norm(p)) for p in BASIS[l]])
    return mu / d[:, None] * (R / d[:, None]) ** l * harmonics(l, n) / normalization


def projected_gradient(l, pos, baseline):
    d = np.linalg.norm(pos, axis=1)
    n = pos / d[:, None]
    scalar = harmonics(l, n)
    radial = (n * baseline).sum(axis=1)
    elements = []
    for col, p in enumerate(BASIS[l]):
        val = -(2 * l + 1) * radial * scalar[:, col]
        for powers, v in p.items():
            for axis, order in enumerate(powers):
                if order:
                    prod = float(v) * order * baseline[:, axis]
                    for j, k in enumerate(powers):
                        prod = prod * n[:, j] ** (k - int(j == axis))
                    val += prod
        elements.append(val * (R / d) ** (l + 1) / d)
    return np.column_stack(elements)


def spacecraft(raw):
    records = {-177: {}, -181: {}}
    for path, url in requests(raw):
        text = path.read_text()
        target = int(path.stem.split("_")[-1])
        if "GRAIL_MERGED_DE421" not in text:
            raise ValueError("Check Horizons trajectory revision")
        for a in csv.reader(
            text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
        ):
            records[target][float(a[0])] = [float(x) * 1000 for x in a[2:5]]
    if records[-177].keys() != records[-181].keys():
        raise ValueError("Ebb and Flow epochs differ")
    days = []
    phases = []
    for phase, begin, end in PHASES:
        start = begin.toordinal() + 1721424.5
        stop = end.toordinal() + 1721424.5
        use = sorted(t for t in records[-177] if start <= t < stop)
        if len(use) != (end - begin).days * 240:
            raise ValueError("Missing or repeated six-minute orbit epochs")
        days.extend(use)
        phases.extend([phase] * len(use))
    return (
        np.array(days),
        np.array(phases),
        *[np.array([records[k][t] for t in days]) for k in (-177, -181)],
    )


def group_by_order(modes):
    return np.column_stack(
        [modes[:, 0]]
        + [modes[:, i : i + 2].sum(axis=1) for i in range(1, modes.shape[1], 2)]
    )


def regression(design, response, weight):
    x = design * weight[:, None] ** 0.5
    scale = np.linalg.norm(x, axis=0)
    y = response * weight**0.5
    coef, _, rank, _ = np.linalg.lstsq(x / scale, y, rcond=None)
    if rank != len(scale):
        raise ValueError("Lunar transfer is rank deficient")
    coef /= scale
    residual = response - design @ coef
    return coef, float(np.sqrt(np.average(residual**2, weights=weight)))


def phase_demean(data, phase):
    out = data.copy()
    for name in set(phase):
        mask = phase == name
        out[mask] -= out[mask].mean(axis=0)
    return out


def reconstruct(raw, spk_path, pck_path, out):
    out.mkdir(parents=True, exist_ok=True)
    jd, phase, ebb, flow = spacecraft(raw)
    with SPK.open(str(spk_path)) as ep, closing(PCK.open(str(pck_path))) as pk:
        seg = next(
            s for s in pk.segments if s.initial_jd <= jd[0] and s.final_jd >= jd[-1]
        )
        rotation = Rotation.from_euler(
            "ZXZ", seg.compute(2451545.0, jd - 2451545.0, False).T
        )
        moon = ep[3, 301].compute(jd)
        earth = rotation.inv().apply((ep[3, 399].compute(jd) - moon).T) * 1000
        sun = (
            rotation.inv().apply(
                (ep[0, 10].compute(jd) - ep[0, 3].compute(jd) - moon).T
            )
            * 1000
        )
        a, b = rotation.inv().apply(ebb), rotation.inv().apply(flow)
    baseline = b - a
    gap = np.linalg.norm(baseline, axis=1)
    baseline /= gap[:, None]
    gradients = {
        l: projected_gradient(l, b, baseline) - projected_gradient(l, a, baseline)
        for l in (2, 3)
    }
    earth_t = {l: tide(l, earth, EARTH_GM) for l in (2, 3)}
    solar_t = {l: tide(l, sun, SUN_GM) for l in (2, 3)}
    weights = np.where(phase == "PM", 1.0, 0.9)
    # Published doubled PM range-rate error for the two named arcs; approximate by their calendar days.
    weights[np.isin(np.floor(jd - 0.5).astype(int), [2456066, 2456069])] *= 0.25
    near = earth / np.linalg.norm(earth, axis=1)[:, None]
    info = dict(
        epochs=len(jd),
        cadence_minutes=6,
        separation_km=[float(v) / 1000 for v in (min(gap), max(gap))],
        mean_earth_direction=near.mean(axis=0).tolist(),
        phase_counts={name: int((phase == name).sum()) for name, _, _ in PHASES},
        spk_sha256=sha256(spk_path.read_bytes()).hexdigest(),
        pck_sha256=sha256(pck_path.read_bytes()).hexdigest(),
        fits={},
    )
    static = np.column_stack([gradients[l] for l in (2, 3)])
    for field in ("earth", "earth_sun"):
        u = {
            l: earth_t[l] + (solar_t[l] if field == "earth_sun" else 0) for l in (2, 3)
        }
        order = np.column_stack([group_by_order(u[l] * gradients[l]) for l in (2, 3)])
        design = np.column_stack([order, static])
        cross = {}
        for axis in (0, 1, 2):
            h3 = u[2] @ np.array(sector_matrix(2, 3, axis), float).T
            h2 = u[3] @ np.array(sector_matrix(3, 2, axis), float).T * 7 / 5
            z = (gradients[3] * h3).sum(1) + (gradients[2] * h2).sum(1)
            key = field + "_" + "xyz"[axis]
            for label, mask in [
                ("all", np.ones(len(jd), dtype=bool)),
                ("PM", phase == "PM"),
                ("XM", phase == "XM"),
                ("even", np.arange(len(jd)) % 2 == 0),
                ("odd", np.arange(len(jd)) % 2 == 1),
            ]:
                coef, rms = regression(design[mask], z[mask], weights[mask])
                # Residual when ALL degrees and orders at each l share one fitted native coefficient.
                collapsed = np.column_stack(
                    [order[:, :3].sum(1), order[:, 3:].sum(1), static]
                )
                _, shared_rms = regression(collapsed[mask], z[mask], weights[mask])
                info["fits"][key + "_" + label] = dict(
                    k2=coef[:3].tolist(),
                    k3=coef[3:7].tolist(),
                    unresolved_accel_rms_m_s2=rms,
                    common_order_accel_rms_m_s2=shared_rms,
                )
            if axis == 0:
                x = phase_demean(u[3], phase)
                v = phase_demean(h3, phase)
                ratio = []
                for idx in ([0], [1, 2], [3, 4], [5, 6]):
                    ratio.append(
                        float((x[:, idx] * v[:, idx]).sum() / (x[:, idx] ** 2).sum())
                    )
                info["fits"][field + "_potential_only"] = dict(k3=ratio)
                cross[3] = h3
        if field == "earth_sun":
            # Pair of held clocks on the opposite x axes 50 km above the reference sphere.
            # Remove static offsets per mission; correct direct tide and kinetic terms separately.
            readout = (
                -2
                * (R / (R + 50000)) ** 4
                * harmonics(3, np.array([[1.0, 0.0, 0.0]]))[0]
                / C**2
            )
            native = phase_demean(u[3] @ readout, phase)
            mixed = phase_demean(cross[3] @ readout, phase)
            days = np.floor(jd - 0.5).astype(int)
            records = [
                (
                    day + 0.5,
                    phase[days == day][0],
                    f"{np.mean(native[days==day]):.14e}",
                    f"{np.mean(mixed[days==day]):.14e}",
                )
                for day in np.unique(days)
            ]
            write_csv(
                out / "clock_days.csv",
                ["jd_tdb_start", "phase", "native_fraction", "mixed_fraction"],
                records,
            )
    (out / "geometry.json").write_text(
        json.dumps(info, indent=2, allow_nan=False) + "\n"
    )
    # Hash only returned samples. JPL response headers also contain the time of generation.
    write_csv(
        out / "orbit_sources.csv",
        ["file", "samples_sha256", "url"],
        [
            (
                path.name,
                sha256(
                    path.read_text().split("$$SOE")[1].split("$$EOE")[0].encode()
                ).hexdigest(),
                url,
            )
            for path, url in requests(raw)
        ],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("raw", "spk", "pck", "out"):
        p.add_argument("--" + key, required=True, type=Path)
    opt = p.parse_args()
    reconstruct(opt.raw, opt.spk, opt.pck, opt.out)
