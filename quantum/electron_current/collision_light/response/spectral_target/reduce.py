"""Form photon, electron and angle-integrated readings from complete collision columns."""

import argparse
import json
from math import fsum, sqrt
from pathlib import Path

import numpy as np
from scipy.special import spherical_jn

from ... import angular, generate, readout, records
from .. import experiment, mixture
from ..angular_exchange import heldout, primary
from ..material_channels import (
    born,
    calibration,
    capture,
    integrals,
    measurements,
    model,
    n3,
)
from ..prompt_light import detector, project, study as light
from . import solve, waves

HERE = Path(__file__).parent
DATA = HERE / "data"
WORK = Path("build/hydrogen-spectral-target")


def angle_sets(energy):
    e = str(float(energy))
    if energy == 19.6:
        rows = records.rows(HERE / "williams19-angular.csv")
        resolved = {int(r["angle_deg"]) for r in rows}
        return resolved, resolved
    if energy == 54.4:
        resolved = {r["angle_deg"] for r in measurements.observations()}
        low = {
            r.angle
            for panel in ("photon", "summed", "orbitals")
            for r in primary.points(panel)
        }
        low.update(
            int(r["angle_deg"])
            for r in records.rows(experiment.HERE / "channel_transfer/orbitals.csv")
        )
        for path in ("stokes_2004.csv", "correlations_2006.csv"):
            low.update(int(r["angle"]) for r in records.rows(readout.DATA / path))
        return resolved, low | resolved
    if energy == 50:
        return set(), {r["angle_deg"] for r in heldout.observations()}
    angles = set()
    for path in (
        records.impact.HERE / "data" / "impact_angles.csv",
        records.impact.HERE / "data" / "impact_ratios.csv",
        experiment.HERE / "elastic.csv",
    ):
        angles.update(
            int(r["angle_deg"])
            for r in records.rows(path)
            if str(float(r["energy_eV"])) == e
        )
    if energy == 100:
        angles.update(r["angle_deg"] for r in mixture.measurements())
    return set(), angles


def low_columns(data, d, cfg, blocks):
    grid, green = generate.GRID, generate.GREEN
    low = data["visible"]
    info = generate.low_target(max(cfg.inner, cfg.bound_radius))
    energy = str(float(d["energy"]))
    ki = d["ki"]
    rows = {}
    ground_field = green.field(0, 0, 0)
    for J, row in data["partials"][energy].items():
        j = int(J)
        incident = grid.r * sqrt(ki) * spherical_jn(j, ki * grid.r)
        potential = angular.coulomb(0, j, 0, j, j, 0) * ground_field - 1 / grid.r
        first = float(-4 * np.dot(grid.w * incident * incident, potential))
        ground = row["open"][0]
        if ground[:2] != [low[0], j]:
            raise ValueError("Ground-channel identity missing")
        cols = [[0, j, *[capture.pair(complex(*v) - 1) for v in ground[2:4]], first]]
        for a, k, spins, first in blocks[j]:
            if a in low:
                cols.append([low.index(a), k, *map(capture.pair, spins), first])
        rows[J] = dict(columns=cols)
    return dict(
        settings=dict(lmax=112, inner=cfg.inner), target=info, partials={energy: rows}
    )


def outgoing(data, direct, kind, strength):
    out = {}
    flux = 0.0
    for J, row in data["partials"][str(float(direct["energy"]))].items():
        waves, dark = model.update(data, row, kind, strength)
        for spin in (0, 1):
            norm = abs(complex(*row["open"][0][2 + spin])) ** 2 + fsum(
                abs(pair[spin]) ** 2 for pair in waves.values()
            )
            norm += fsum(abs(z) ** 2 for z in dark[spin])
            flux = max(flux, abs(norm - 1))
        out[int(J)] = [(a, j, waves[a, j], first) for a, j, first in direct["born"][J]]
    return out, flux


def load(states, radius, energy, work):
    folder = work / f"n{states}-r{radius}"
    cfg = solve.configuration(states, radius, folder)
    direct = json.loads(json.dumps(born.calculate(states, folder, energy, config=cfg)))
    data = capture.read_sectors(states, folder, [energy], compare_old=False)
    return cfg, direct, data


def fit(states, radius, work):
    cfg, direct, data = load(states, radius, 100.0, work)
    blocks, _ = outgoing(data, direct, "raw", 0)
    low = low_columns(data, direct, cfg, blocks)
    return calibration.fit(states, data, run=low, kinds=("coulomb", "uniform"))


def calculate(states, radius, energy, work, modes, *, outgoing_rule=None):
    cfg, direct, data = load(states, radius, energy, work)
    regions, angles = angle_sets(energy)
    quadrature = (144, 224) if regions else ()
    projections = {
        order: integrals.generate_projector(direct, order) for order in quadrature
    }
    magnetic = (
        project.projected(direct, 512) if energy in (50, 54.4, 55, 100, 200) else None
    )
    grid, orbitals = generate.GRID, generate.TARGET
    levels = {
        f"{l+i+1}{'spd'[l]}": orbitals[int(a)]
        for a, (l, i) in direct["targets"].items()
    }
    output = dict(
        states=states,
        bound_radius=radius,
        contact_radius=cfg.inner,
        energy=energy,
        sectors=len(direct["born"]),
        target_energies={k: o.energy for k, o in levels.items()},
        oscillator_strengths={
            k: float(
                (2 / 3)
                * (o.energy - orbitals[0].energy)
                * ((orbitals[0].wave * grid.r) @ o.wave) ** 2
            )
            for k, o in levels.items()
            if k.endswith("p")
        },
        laws={},
    )
    for name, g in modes.items():
        if outgoing_rule is None:
            kind = {"raw": "raw", "uniform": "uniform"}.get(name, "coulomb")
            local = model.local_strength(
                {"settings": {"inner": cfg.inner}}, kind, g, energy
            )
            blocks, flux = outgoing(data, direct, kind, local)
        else:
            local = g
            blocks, flux = outgoing_rule(data, direct, local)
        low = low_columns(data, direct, cfg, blocks)
        angular_rows = {
            a: n3.angular_readout(direct, blocks, a) for a in sorted(regions)
        }
        low_rows = {a: readout.intensities(low, energy, a) for a in sorted(angles)}
        differences = [
            abs(row[k] - low_rows[a][v])
            for a, row in angular_rows.items()
            for k, v in (("2s", "two_s"), ("2p", "two_p"))
        ]
        if max(differences, default=0) > 1e-11:
            raise ArithmeticError(
                "The two independent low-state detector paths disagree"
            )
        totals = {
            order: n3.projected_totals(direct, p, blocks)
            for order, p in projections.items()
        }
        cut = {a: n3.angular_readout(direct, blocks, a, 96) for a in sorted(regions)}
        output["laws"][name] = dict(
            strength=g,
            local_strength=local,
            flux_error=flux,
            low_state_crosscheck=max(differences, default=0),
            angles=angular_rows,
            low=low_rows,
            totals=totals,
            angles96=cut,
            lifetime_ns=records.lifetime_ns(low["target"]),
        )
        if totals:
            accounting = waves.by_angular_momentum(direct, projections[224], blocks)
            for k, q in accounting.items():
                if (
                    abs(
                        totals[224][k]
                        - fsum(q["partial_waves"] + [q["unresolved_direct"]])
                    )
                    > 1e-12
                ):
                    raise ArithmeticError(
                        "Angular-momentum decomposition lost cross section"
                    )
            output["laws"][name]["by_J"] = accounting
        if magnetic is not None:
            populations = detector.from_columns(direct, magnetic, blocks)
            output["laws"][name]["light"] = light.from_populations(populations, energy)
            if (
                totals
                and max(
                    abs(detector.total(p) - totals[224][k])
                    for k, p in populations.items()
                )
                > 1e-8
            ):
                raise ArithmeticError("Magnetic and full angular integration disagree")
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("states", type=int)
    p.add_argument("energies", type=float, nargs="*")
    p.add_argument("--radius", type=int, default=40)
    p.add_argument("--work", type=Path, default=WORK)
    p.add_argument("--out", type=Path, default=DATA)
    p.add_argument("--fit", action="store_true")
    p.add_argument(
        "--modes",
        nargs="+",
        choices=("raw", "transfer", "calibrated", "uniform"),
        default=["raw", "transfer", "calibrated", "uniform"],
    )
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    file = a.out / "fit34-r40.json"
    if a.fit:
        if (a.states, a.radius) != (34, 40):
            raise ValueError(
                "Only the primary 34-orbital target supplies a new calibration"
            )
        generate.save_json(file, fit(a.states, a.radius, a.work))
    strengths = {}
    for name in a.modes:
        if name == "raw":
            strengths[name] = 0.0
        elif name == "transfer":
            strengths[name] = measurements.calibration(34, "coulomb")
        else:
            strengths[name] = json.loads(file.read_bytes())[
                "uniform" if name == "uniform" else "coulomb"
            ]["joint"]
    for energy in a.energies:
        result = calculate(a.states, a.radius, energy, a.work, strengths)
        generate.save_json(a.out / f"n{a.states}-r{a.radius}-{energy}.json", result)
        print(f"{a.states} states, {a.radius} Bohr, {energy} eV complete", flush=True)
