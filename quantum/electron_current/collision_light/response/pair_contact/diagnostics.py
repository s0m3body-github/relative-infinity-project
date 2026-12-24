"""Enclose the contact strength and test an arbitrary isotropic 2s repair on the measured angles."""

import argparse
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np
from ... import generate, readout, records
from .. import original
from ..angular_exchange import heldout, primary
from ..material_channels import capture, measurements
from ..prompt_light import scale as optical
from ..spectral_target import bounds as reciprocal_bounds, reduce
from . import fit, model, physics


def intervals(mask, edges):
    starts = np.flatnonzero(mask & ~np.r_[False, mask[:-1]])
    ends = np.flatnonzero(mask & ~np.r_[mask[1:], False])
    return [
        [float(edges[i]), float(edges[j + 1])]
        for i, j in zip(starts, ends, strict=True)
    ]


def angular_data():
    sums = {r.angle: r for r in primary.points("summed")}
    ratios = list(records.rows(measurements.model.DATA / "williams1981_ratios.csv"))
    return sums, {int(r["angle_deg"]): r for r in ratios}


def scale_check():
    sums, ratios = angular_data()
    allowed = {}
    for angle, r in ratios.items():
        s = sums[angle]
        bands = [(s.observed - s.two_sd, s.observed + s.two_sd)]
        for field in ("s_over_p", "p_over_Q"):
            obs, err = float(r[field]), float(r[field + "_2sd"])
            bands.append((obs - err, obs + err))
        allowed[angle] = physics.optical_window(*bands)
    lower = max(allowed, key=lambda a: allowed[a][0])
    upper = min(allowed, key=lambda a: allowed[a][1])
    lo, hi = allowed[lower][0], allowed[upper][1]
    james = optical.compatibility()["james_interval"]
    return dict(
        by_angle=allowed,
        intersection=[lo, hi],
        binding_angles=[lower, upper],
        james=james,
        minimum_downward_sum_scale=1 - james[1] / lo,
    )


def contact_problem(n, energy, work, angles, scale):
    det, sectors, direct, low, _, _ = model.prepare(n, energy, work, angles, scale)
    cfg = reduce.solve.configuration(n, 40, work / f"n{n}-r40")
    source = capture.read_sectors(n, work / f"n{n}-r40", [float(energy)], compare_old=False)
    return det, sectors, direct, low, source, cfg, model.outgoing


def scan(n, work, training, cells, *, problem=contact_problem):
    sums, ratios = angular_data()
    energies = {
        54.4: sorted(sums),
        50: sorted(r["angle_deg"] for r in heldout.observations()),
    }
    for energy in (100.0, 200.0):
        energies[energy] = [
            int(r["angle_deg"])
            for r, _ in original.published()
            if float(r["energy_eV"]) == energy
        ]
    checks = {}
    edges = np.linspace(-1, 1, cells + 1)
    centres = (edges[1:] + edges[:-1]) / 2
    bounds = {}
    inner = {}
    outer = {}
    nominal = {}
    for energy, angles in energies.items():
        det, sectors, direct, low, source, cfg, outgoing = problem(
            n, energy, work, angles, training["scale"]
        )
        # Check both phase limits and the fitted value by direct projection.
        defects = []
        for g in (-1.0, training["primary"]["strength"], 1.0):
            blocks, flux = outgoing(sectors, direct, g, training["scale"])
            independent = reduce.low_columns(source, direct, cfg, blocks)
            exact = [readout.intensities(independent, energy, a) for a in angles]
            predicted = det.roots([g])[0] ** 2
            diff = max(
                abs(r[k] - v[j])
                for r, v in zip(exact, predicted, strict=True)
                for j, k in enumerate(("two_s", "two_p", "excitation"))
            )
            if diff > 1e-9:
                raise ArithmeticError(
                    "Polynomial and direct angular detectors disagree"
                )
            defects.append(dict(strength=g, maximum=float(diff), flux=flux))
        checks[energy] = defects
        root = det.roots(centres)
        delta = det.error(1 / cells)
        vmin = np.maximum(0, root - delta) ** 2
        vmax = (root + delta) ** 2
        val = root**2

        def add(key, a, channel, band):
            j = angles.index(a)
            if channel == "ratio":
                if np.any(vmin[:, j, 1] <= 0):
                    raise ArithmeticError("Unbounded ratio")
                v = val[:, j, 0] / val[:, j, 1]
                lo, hi = vmin[:, j, 0] / vmax[:, j, 1], vmax[:, j, 0] / vmin[:, j, 1]
            else:
                v, lo, hi = val[:, j, channel], vmin[:, j, channel], vmax[:, j, channel]
            inner[key] = (lo >= band[0]) & (hi <= band[1])
            outer[key] = (hi >= band[0]) & (lo <= band[1])
            nominal[key] = (v >= band[0]) & (v <= band[1])
            bounds[key] = dict(
                band=band,
                enclosure=[float(min(lo)), float(max(hi))],
                sampled_range=[float(min(v)), float(max(v))],
                at_sample_max=float(centres[np.argmax(v)]),
            )

        if energy == 54.4:
            for a, r in sums.items():
                add(f"sum{a}", a, 2, [r.observed - r.two_sd, r.observed + r.two_sd])
                obs, err = (float(ratios[a][k]) for k in ("s_over_p", "s_over_p_2sd"))
                add(f"ratio{a}", a, "ratio", [obs - err, obs + err])
            for r in primary.points("orbitals"):
                add(
                    f"{r.angle}_{r.label}",
                    r.angle,
                    int(r.channel == "two_p"),
                    [r.observed - r.two_sd, r.observed + r.two_sd],
                )
        elif energy == 50:
            for r in heldout.observations():
                a = r["angle_deg"]
                add(
                    f"50_{a}",
                    a,
                    2,
                    [2 * r["lower"] - r["observed"], 2 * r["upper"] - r["observed"]],
                )
                add(f"wide50_{a}", a, 2, [r["wide_low"], r["wide_high"]])
        else:
            for a, lo, hi, _, details in reciprocal_bounds.settings(energy, low):
                key = f"original{energy:g}_{a}"
                add(key, a, 2, [lo, hi])
                bounds[key].update(details)
    groups = {
        "six_ratios": [k for k in bounds if k.startswith("original")],
        "sum_ratio100": ["sum100", "ratio100"],
        "sum80_100": ["sum80", "sum100"],
        "all50": [k for k in bounds if k.startswith("50_")],
        "wide50": [k for k in bounds if k.startswith("wide50_")],
    }
    groups["all50_sum100"] = groups["all50"] + ["sum100"]
    groups["all50_ratio100"] = groups["all50"] + ["ratio100"]
    groups["all50_six"] = groups["all50"] + groups["six_ratios"]
    groups.update({k: [k] for k in bounds})
    regions = {}
    for key, items in groups.items():
        q = np.logical_and.reduce([nominal[i] for i in items])
        regions[key] = dict(
            outer=intervals(np.logical_and.reduce([outer[i] for i in items]), edges),
            inner=intervals(np.logical_and.reduce([inner[i] for i in items]), edges),
            witness=(
                float(centres[np.flatnonzero(q)[len(np.flatnonzero(q)) // 2]])
                if q.any()
                else None
            ),
        )
    return dict(cells=cells, bounds=bounds, regions=regions, direct_checks=checks)


def isotropic(n, work, training, kind):
    sums, ratios = angular_data()
    cfg, direct, data = reduce.load(n, 40, 54.4, work)
    if kind == "pair":
        blocks, _ = model.outgoing(
            model.sectors(data, direct),
            direct,
            training["primary"]["strength"],
            training["scale"],
        )
    else:
        g = (
            readout.archive(reduce.DATA / "fit34-r40.json")["coulomb"]["joint"]
            if kind == "calibrated"
            else 0
        )
        blocks, _ = reduce.outgoing(data, direct, "coulomb" if g else "raw", g)
    low = reduce.low_columns(data, direct, cfg, blocks)
    rings = {}
    waves = {}
    reference_pass = []
    for a, r in sums.items():
        speed, (singlet, triplet) = readout.amplitudes(low, 54.4, a)[1]
        p = readout.intensities(low, 54.4, a)["two_p"]
        fixed = 0.75 * speed * abs(triplet) ** 2
        waves[a] = dict(singlet=[singlet.real, singlet.imag], triplet=fixed, p=p)
        ratio = ratios[a]
        obs, err, ref = [
            float(ratio[k]) for k in ("s_over_p", "s_over_p_2sd", "kingston_s_over_p")
        ]
        for label, lo, hi, passes in (
            (
                "sum",
                r.observed - r.two_sd - p,
                r.observed + r.two_sd - p,
                measurements.printed_inside(r.reference, r.observed, r.two_sd / 2),
            ),
            (
                "ratio",
                p * (obs - err),
                p * (obs + err),
                measurements.printed_inside(ref, obs, err / 2),
            ),
        ):
            key = f"{label}{a}"
            rings[key] = (
                -singlet,
                sqrt(max(0, (lo - fixed) / (0.25 * speed))),
                sqrt((hi - fixed) / (0.25 * speed)) if hi >= fixed else -1.0,
            )
            if passes:
                reference_pass.append(key)

    def solve(keys):
        selection = [rings[k] for k in keys]
        z = physics.witness(selection)
        singles = [k for k in keys if physics.witness([rings[k]]) is None]
        pairs = []
        for x, y in combinations([k for k in keys if k not in singles], 2):
            c, lo, hi = rings[x]
            d, mi, ma = rings[y]
            gap = max(abs(c - d) - hi - ma, lo - abs(c - d) - ma, mi - abs(c - d) - hi)
            if gap > 1e-12:
                pairs.append(dict(keys=[x, y], gap=gap))
        return dict(
            keys=keys,
            witness=[z.real, z.imag] if z is not None else None,
            impossible_single=singles,
            disjoint_pairs=sorted(pairs, key=lambda q: -q["gap"]),
        )

    return dict(
        waves=waves,
        rings={k: [c.real, c.imag, a, b] for k, (c, a, b) in rings.items()},
        all=solve(list(rings)),
        reference_passing=solve(reference_pass),
        two_at_100=solve(["sum100", "ratio100"]),
        sums=solve([k for k in reference_pass if k.startswith("sum")]),
        ratios=solve([k for k in reference_pass if k.startswith("ratio")]),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--states", type=int, default=34)
    p.add_argument("--work", type=Path, default=reduce.WORK)
    p.add_argument("--cells", type=int, nargs="+", default=[4096, 8192])
    a = p.parse_args()
    training = readout.archive(fit.DATA / "fit.json")
    out = dict(
        optical=scale_check(),
        isotropic={
            k: isotropic(a.states, a.work, training, k)
            for k in ("raw", "calibrated", "pair")
        },
        strengths={str(c): scan(a.states, a.work, training, c) for c in a.cells},
    )
    generate.save_json(fit.DATA / f"diagnostics{a.states}.json", out)
