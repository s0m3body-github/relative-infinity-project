"""Score a single interior pair cost against the unchanged higher angular waves."""

import sys
from copy import deepcopy
from itertools import pairwise

import numpy as np
from numpy.polynomial import Polynomial as Poly

from quantum.electron_current.collision_light import readout

from . import exit_campaign as camp
from .backward_comparison import intervals
from .encounter_forecast import SECTORS, reconstruct
from .orbital_shape import raw_target
from .parallel_reductions import parents
from .science import evidence, verdict
from .target_response import WAVES, collision_packet


def roots(poly):
    return [
        float(z.real)
        for z in poly.trim().roots()
        if abs(z.imag) < 1e-8 and 0 < z.real < 1
    ]


def extrema(num, den):
    if min(den(x) for x in [0.0, 1.0, *roots(den.deriv())]) <= 0:
        raise ArithmeticError("Nonpositive detector denominator")
    points = [0.0, 1.0, *roots(num.deriv() * den - num * den.deriv())]
    values = [float(num(x) / den(x)) for x in points]
    return [min(values), max(values)]


def compatible(constraints):
    # Between consecutive real roots the sign of each polynomial is fixed.
    polys = [p / max(1e-30, max(abs(p.coef))) for p in constraints]
    edges = sorted({0.0, 1.0, *(x for p in polys for x in roots(p))})
    points = edges + [(a + b) / 2 for a, b in pairwise(edges)]
    return any(all(p(x) >= -1e-9 for p in polys) for x in points)


def columns(packet, record, strength):
    out = deepcopy(packet)
    columns = out["partials"][str(record["energy_eV"])]["0"]["columns"]
    for old, new in zip(columns, record["runs"][str(strength)]["columns"], strict=True):
        if old[:2] != new[:2] or not np.allclose(old[3], new[3], rtol=0, atol=1e-8):
            raise ArithmeticError("Unexpected change to a triplet or channel label")
        old[2] = new[2]
    return out


def products(zero, one, pole):
    d = Poly([1.0, pole - 1])
    d2 = Poly(np.convolve(d.coef, d.coef.conjugate()).real)

    def amp(k, spin):
        a, b = zero[k][1][spin], one[k][1][spin]
        return d * a + Poly([0.0, (b - a) * (1 + pole)])

    def density(i, j):
        z = Poly([0j])
        for spin, weight in enumerate(readout.SPIN_WEIGHTS):
            a, b = amp(i, spin), amp(j, spin)
            z += a * Poly(b.coef.conjugate()) * weight
        return z * zero[i][0]

    def real(z):
        return Poly(z.coef.real)

    s, p0, p1 = [real(density(i, i)) for i in (1, 2, 3)]
    p = p0 + 2 * p1
    coherence = density(3, 2)
    return {
        "two_s": (s, d2),
        "two_p": (p, d2),
        "excitation": (s + p, d2),
        "s_over_p": (s, p),
        "lam": (p0, p),
        "real": (real(coherence), p),
        "imag": (Poly(coherence.coef.imag), p),
    }


def score(packet, record, rows):
    energy = record["energy_eV"]
    old = packet["partials"][str(energy)]["0"]["columns"]
    cold = record["runs"]["0.0"]["columns"]
    if [v[:2] for v in old] != [v[:2] for v in cold] or not np.allclose(
        [v[2:4] for v in old], [v[2:4] for v in cold], rtol=0, atol=1e-8
    ):
        raise ArithmeticError("Zero cost fails the archived scattering replay")
    unit, check = [columns(packet, record, g) for g in (1.0, 0.125)]
    angles = sorted({r["angle"] for r in rows})
    by_angle = {}
    defect = 0.0
    for a in angles:
        v = products(
            readout.amplitudes(packet, energy, a),
            readout.amplitudes(unit, energy, a),
            complex(*record["pole"]),
        )
        direct = readout.intensities(check, energy, a)
        direct["s_over_p"] = direct["two_s"] / direct["two_p"]
        for key, (num, den) in v.items():
            x = 1 / 9  # U=1/8
            defect = max(defect, abs(num(x) / den(x) - direct[key]))
        by_angle[a] = v
    if defect > 1e-7:
        raise ArithmeticError("Detector failed independent one-eighth Hartree check")
    lower, upper = intervals(rows)
    evidence_rows = []
    required = []
    pair = []
    for r, lo, hi in zip(rows, lower, upper, strict=True):
        a, key = r["angle"], r["channel"]
        num, den = by_angle[a][key]
        bounds = extrema(num, den)
        conditions = [num - lo * den, hi * den - num]
        ref = r.get("reference")
        if ref is not None and lo <= ref <= hi:
            required.extend(conditions)
        if key == "s_over_p" and a in (30, 90):
            pair.extend(conditions)
        observed = r["data"]["observed"]
        evidence_rows.append(
            {
                "angle": a,
                "panel": r["panel"],
                "channel": key,
                "observed": observed,
                "band": [lo, hi],
                "reference": ref,
                "zero": num(0) / den(0),
                "zero_residual": num(0) / den(0) - observed,
                "reference_residual": ref - observed if ref is not None else None,
                "range": bounds,
                "num": num.coef.tolist(),
                "den": den.coef.tolist(),
            }
        )
    out = {
        "rows": evidence_rows,
        "reference_passing_compatible": compatible(required) if required else None,
        "detector_check_maximum_difference": defect,
    }
    if pair:
        s1, p1 = by_angle[30]["s_over_p"]
        s2, p2 = by_angle[90]["s_over_p"]
        out.update(
            shape_range=extrema(s2 * p1, p2 * s1),
            shape_zero=(s2(0) * p1(0)) / (p2(0) * s1(0)),
            both_ratio_bands_compatible=compatible(pair),
        )
    return out


def run(model, energy):
    packets, hashes = parents(
        ("hydrogen-pair-occupation", "hydrogen-surface-counts", *SECTORS, *WAVES),
        revision_group=lambda p: tuple(sorted(p)),
    )
    files = {k: v for p, f in packets if "block" not in p for k, v in f.items()}
    record, panel = files["pair-occupation.json"], files["surface-counts.json"]
    if (
        any(
            (v["model"], v[e]) != (model, energy)
            for v, e in ((record, "energy_eV"), (panel, "energy"))
        )
        or panel["kind"] != "phase"
    ):
        raise ValueError("Mismatched incident preparation")
    waves = [(p, f) for p, f in packets if "block" in p]
    if model in ("34", "36"):
        if energy == 30:
            packet = reconstruct(int(model), energy, waves, raw=True)[0]
        else:
            camp.stage(camp.groups()[f"n{model}-e{energy:g}"])
            packet = raw_target(int(model), energy, camp.ROOT / "incident")
    else:
        packet, flux, _ = collision_packet(model, (waves, {}), energy)
        if flux > 2e-6:
            raise ArithmeticError("Unbalanced archive")
    evidence(
        "pair-occupation-detector",
        {
            "model": model,
            "energy": energy,
            "inputs": hashes,
            **score(packet, record, panel["rows"]),
        },
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], float(sys.argv[2]))
