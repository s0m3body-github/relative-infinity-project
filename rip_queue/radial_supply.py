"""Check the angle-integrated 2p budget of the six-energy angular fits."""

import json
from math import degrees, acos, sqrt, pi
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.material_channels import (
    integrals,
)
from quantum.electron_current.collision_light.response.orbital_mixing import supply
from .radial_inputs import ROOT
from . import radial_mixing as mix
from .radial_replay import model
from .phase_transfer import source
from .data import save, sha
from .g_return import jsonable

ENERGY = 54.4
REPORT = Path("repo/continuity/hydrogen-radial.json")


def project(run, order, energy=ENERGY):
    t = run["target"]
    ki = sqrt(2 * energy / readout.HARTREE_EV)
    spec = dict(ki=ki, k={}, targets={}, edge=t["edge"], overlaps={}, born={})
    for a in (1, 2):
        spec["k"][str(a)] = sqrt(ki**2 + 2 * (t["energies"][0] - t["energies"][a]))
        spec["targets"][str(a)] = (a - 1, 2 - a)
        spec["overlaps"][str(a)] = t["overlaps"][a]
    for j, d in run["partials"][str(float(energy))].items():
        spec["born"][j] = [(a, l, v) for a, l, _, _, v in d["columns"] if a in (1, 2)]
    return integrals.generate_projector(spec, order)


def counts(run, proj, energy=ENERGY):
    ki2 = 2 * energy / readout.HARTREE_EV
    total = np.array([proj["born_totals"][str(a)] for a in (1, 2)])
    upper = total.sum()
    for j, block in run["partials"][str(float(energy))].items():
        weight = pi * (2 * int(j) + 1) / ki2
        cols = {
            (a, l): (complex(*s), complex(*t), first)
            for a, l, s, t, first in block["columns"]
        }
        for spin, ws in enumerate(readout.SPIN_WEIGHTS):
            norm = off = 0.0
            for a, l, r, i in proj["projected"][j]:
                z = cols[a, l][spin]
                v = complex(r, i)
                shift = v - 1j * cols[a, l][2]
                norm += abs(z) ** 2
                off += abs(shift) ** 2
                total[a - 1] += ws * weight * (abs(z + shift) ** 2 - abs(v) ** 2)
                upper -= ws * weight * abs(v) ** 2
            upper += ws * weight * (sqrt(norm) + sqrt(off)) ** 2
    return (
        dict(
            two_s=total[0],
            two_p=total[1],
            total=total.sum(),
            signed_widths=(total[1] - 2.79) / 0.24 if energy == ENERGY else None,
        ),
        upper,
    )


def integrate(run, order):
    x, w = roots_legendre(order)
    signals = [readout.intensities(run, ENERGY, degrees(acos(u))) for u in x]
    return {k: 2 * pi * np.dot(w, [s[k] for s in signals]) for k in ("two_s", "two_p")}


def minimum_s(run, proj, lower):
    """The measured 20 degree 2s count imposes a positive integrated cost."""
    speed, spin = readout.amplitudes(run, ENERGY, 20, born_only=True)[1]
    incident = sqrt(2 * ENERGY / readout.HARTREE_EV)
    retained = 0j
    for j, y in enumerate(supply.harmonics(112, 20)):
        (v,) = [
            complex(r, i)
            for a, l, r, i in proj["projected"][str(j)]
            if (a, l) == (1, j)
        ]
        retained += y * v * sqrt(pi * (2 * j + 1)) / (1j * incident)
    tail = abs(sqrt(speed) * spin[0] - retained)
    if tail >= 1e-5:
        raise ArithmeticError("2s completion exceeds allowance")
    return tail, supply.lower_integral(lower, 1e-5, supply.kernel(112, 20))


def evaluate(atom, records, lower):
    path = ROOT / "inputs.json"
    key = f"{atom}-54.4"
    raw = source(path)[key]["run"]
    waves = dict(bare=raw)
    for fit in ("all", "expanded"):
        f = records[fit]["winner"]
        b = model(path, key, f)
        waves[fit], _ = mix.apply(
            raw, ENERGY, b.names, b.phase @ f["coefficients"], mix.ANGLES[f["mode"]]
        )
    orders = {}
    for order in (144, 224, 320):
        proj = project(raw, order)
        table = orders[str(order)] = {}
        table["tail20"], table["minimum_s"] = minimum_s(raw, proj, lower)
        for label, run in waves.items():
            table[label], cap = counts(run, proj)
            if label == "bare":
                table["upper"] = cap
            if abs(cap - table["upper"]) > 1e-10:
                raise ArithmeticError("Rotation changed available supply")
    print(atom, orders["320"], flush=True)
    direct = {k: integrate(run, 240) for k, run in waves.items()}
    defect = {
        k: max(abs(v[q] - orders["320"][k][q]) for q in v) for k, v in direct.items()
    }
    if max(defect.values()) > 1e-8:
        raise ArithmeticError("Disagreement with direct angular integration")
    return dict(orders=orders, direct=direct, defect=defect)


def main():
    report = json.loads(REPORT.read_bytes())
    if report["parents"]["inputs"] != sha(ROOT / "inputs.json"):
        raise ValueError("Inconsistent target archive")
    rows = report["searches"]["reduction"]["folds"]
    (control,) = [
        r
        for r in report["measurements"]["54.4"]
        if r["angle"] == 20 and r["panel"] == "2s method 2"
    ]
    if not control["priority"] or control["lower"] != 0.099:
        raise ValueError("Unexpected Williams reduction")
    out = dict(
        angular_sha256=sha(REPORT),
        control=control,
        kernel=supply.kernel(112, 20),
        measurement=dict(
            observed=2.79,
            lower=2.55,
            upper=3.03,
            reference=2.8526,
            reference_signed=(2.8526 - 2.79) / 0.24,
            source="Williams (1981) Table 2",
            units="Bohr^2",
        ),
        targets={},
    )
    for atom in ("34", "36", "12", "g2"):
        out["targets"][atom] = evaluate(atom, rows, control["lower"])
    save(ROOT / "supply.json", jsonable(out))


if __name__ == "__main__":
    main()
