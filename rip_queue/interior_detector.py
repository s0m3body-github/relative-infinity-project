"""Coherently combine two interior angular sectors at one common strength."""

import csv
from copy import deepcopy
from itertools import product
import sys

import numpy as np

from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response import experiment
from . import exit_campaign as camp
from .backward_comparison import intervals
from .encounter_forecast import SECTORS, reconstruct
from .orbital_shape import raw_target
from .pair_transfer import effective_slope
from .parallel_reductions import parents
from .science import evidence, verdict
from .surface_exchange import EXTENDED
from .target_response import WAVES, collision_packet

MODES = ("2s", "2p")
LEVELS = np.unique(np.r_[0, np.geomspace(1e-7, 100, 181), 0.125, 0.5, 1, 2, np.inf])


def factors(poles, slopes, levels):
    h = np.asarray(poles)
    b = np.asarray(slopes)
    levels = np.asarray(levels)
    finite = np.isfinite(levels)
    u = levels[finite, None] * b
    out = np.zeros((len(levels), len(h)), complex)
    out[finite] = u * (1 + h) / (1 + u * h)
    out[~finite] = np.where(b == 0, 0, (1 + h) / h)
    return out


def observables(amps, speeds):
    norm = (abs(amps) ** 2 @ readout.SPIN_WEIGHTS) * speeds
    elastic, s, p0, p1 = norm.T
    p = p0 + 2 * p1
    coherence = (amps[:, 3] * amps[:, 2].conj() @ readout.SPIN_WEIGHTS) * speeds[3] / p
    return dict(
        elastic=elastic,
        two_s=s,
        two_p=p,
        excitation=s + p,
        s_over_p=s / p,
        lam=p0 / p,
        real=coherence.real,
        imag=coherence.imag,
    )


def prepared(packet, record, strength):
    out = deepcopy(packet)
    cols = out["partials"][str(record["energy"])][str(record["j"])]["columns"]
    zero = record["runs"]["0.0"]["columns"]
    trial = record["runs"][str(strength)]["columns"]
    for old, base, new in zip(cols, zero, trial, strict=True):
        if not (
            old[:2] == base[:2] == new[:2]
            and np.allclose(old[2:4], base[2:4], atol=1e-8, rtol=0)
        ):
            raise ValueError("Different null scattering columns")
        old[2:4] = new[2:4]
    return out


def elastic(energy):
    with (experiment.HERE / "elastic.csv").open() as source:
        for r in csv.DictReader(source):
            if float(r["energy_eV"]) != energy:
                continue
            for key, name, _ in experiment.ELASTIC:
                if r[key]:
                    val, err = float(r[key]), float(r[key + "_se"])
                    yield dict(
                        angle=int(r["angle_deg"]),
                        channel="elastic",
                        panel=name,
                        data=dict(observed=val, lower=val - err, upper=val + err),
                        bars=2,
                        reference=float(r["cco"]),
                    )


def basis(packet, records, energy, angles):
    pp = {
        mode: {g: prepared(packet, r, g) for g in (1.0, 0.125, -0.125)}
        for mode, r in records.items()
    }
    result = {}
    defect = 0.0
    for a in angles:

        def read(p):
            rows = readout.amplitudes(p, energy, a)
            return np.array([s for s, _ in rows]), np.array([v for _, v in rows])

        speed, base = read(packet)
        delta = {}
        for mode, ps in pp.items():
            poles = [complex(*v) for v in records[mode]["poles"]]
            delta[mode] = read(ps[1.0])[1] - base
            for g in (-0.125, 0.125):
                check = base + delta[mode] * factors(poles, [1, 1], [g])[0]
                defect = max(defect, float(np.max(abs(read(ps[g])[1] - check))))
        result[a] = (speed, base, delta)
    if defect > 1e-7:
        raise ArithmeticError("Signed full-detector replay failed")
    return result, defect


def encode(vals):
    return np.stack((vals.real, vals.imag), axis=-1).tolist()


def score(packet, records, rows, energy):
    angles = sorted({r["angle"] for r in rows})
    by_angle, defect = basis(packet, records, energy, angles)
    measured = [r for r in rows if "data" in r]
    lo, hi = intervals(measured)
    ref = np.array(
        [r["reference"] if r.get("reference") is not None else np.nan for r in measured]
    )
    priority = (lo <= ref) & (ref <= hi)
    frozen = np.array([r.get("frozen", np.nan) for r in measured])
    profiles = {}
    for law, orb, spin in product(
        ("occupation", "transfer"), (*MODES, "both"), ("singlet", "triplet", "both")
    ):
        coeff = {}
        for mode, r in records.items():
            b = [effective_slope(law, d, r["total_energy"]) for d in r["diagonal"]]
            coeff[mode] = factors([complex(*h) for h in r["poles"]], b, LEVELS)
            if orb not in (mode, "both"):
                coeff[mode][:] = 0
            if spin != "both":
                coeff[mode][:, int(spin == "singlet")] = 0
        vals = {}
        for a, (speed, base, delta) in by_angle.items():
            amps = base + sum(coeff[m][:, None, :] * delta[m] for m in MODES)
            vals[a] = observables(amps, speed)
        pred = np.array([vals[r["angle"]][r["channel"]] for r in measured]).reshape(
            len(measured), len(LEVELS)
        )
        passed = (lo[:, None] <= pred) & (pred <= hi[:, None])
        protected = priority & passed[:, 0]
        earlier = priority & (lo <= frozen) & (frozen <= hi)
        ratio = np.array(
            [r["channel"] == "s_over_p" and r["angle"] in (30, 90) for r in measured],
            bool,
        )
        info = dict(
            priority=passed[priority].sum(axis=0).tolist(),
            protected=passed[protected].sum(axis=0).tolist(),
            prior_joint=passed[earlier].sum(axis=0).tolist(),
            total=passed.sum(axis=0).tolist(),
        )
        if ratio.sum() == 2:
            info["both_ratios"] = passed[ratio].all(axis=0).tolist()
            info["shape"] = (vals[90]["s_over_p"] / vals[30]["s_over_p"]).tolist()
        profiles["/".join((law, orb, spin))] = info
    raw = {
        a: dict(
            speed=s.tolist(), base=encode(b), delta={m: encode(d[m]) for m in MODES}
        )
        for a, (s, b, d) in by_angle.items()
    }
    return dict(
        rows=rows,
        amplitudes=raw,
        modes={
            m: {k: r[k] for k in ("diagonal", "poles", "total_energy", "defect")}
            for m, r in records.items()
        },
        levels=[float(v) for v in LEVELS[:-1]] + ["blocked-limit"],
        profiles=profiles,
        priority_count=int(priority.sum()),
        prior_joint_count=int(earlier.sum()),
        protected_count=int(protected.sum()),
        measured_count=len(measured),
        detector_check=defect,
    )


def run(model, energy):
    packets, hashes = parents(
        (
            "hydrogen-interior-transfer",
            "hydrogen-interior-small",
            "hydrogen-surface-counts",
            *SECTORS,
            *WAVES,
            *EXTENDED,
        ),
        revision_group=lambda p: tuple(sorted(p)),
    )
    records = {p["mode"]: f["pair-transfer.json"] for p, f in packets if "mode" in p}
    if set(records) != set(MODES) or any(
        (r["model"], r["energy"], r["mode"], r["j"]) != (model, energy, m, i)
        for i, m in enumerate(MODES)
        for r in [records[m]]
    ):
        raise ValueError("Mixed interior preparations")
    panels = [
        f["surface-counts.json"] for _, f in packets if "surface-counts.json" in f
    ]
    if energy == 200 and not panels:
        rows = []
    else:
        (panel,) = panels
        if (panel["model"], panel["energy"], panel["kind"]) != (
            "34" if model == "12" else model,
            energy,
            "phase",
        ):
            raise ValueError("Mismatched surface counts")
        rows = [dict(r) for r in panel["rows"]]
        if model == "12":
            for r in rows:
                r.pop("frozen", None)
                r.pop("original", None)
    rows.extend(elastic(energy))
    waves = [(p, f) for p, f in packets if "block" in p]
    if model in ("angular", "radial"):
        packet, flux, _ = collision_packet(model, (waves, {}), energy)
        if flux > 2e-6:
            raise ArithmeticError("Open flux fails archived tolerance")
    elif energy in (30, 40):
        packet = reconstruct(int(model), energy, waves, raw=True)[0]
    else:
        camp.stage(camp.groups()[f"n{model}-e{energy:g}"])
        packet = raw_target(int(model), energy, camp.ROOT / "incident")
    evidence(
        "interior-detector",
        dict(
            model=model,
            energy=energy,
            inputs=hashes,
            **score(packet, records, rows, energy),
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], float(sys.argv[2]))
