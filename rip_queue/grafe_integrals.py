"""Descriptive transfer to four full-sphere hydrogen forecasts at 30 and 40 eV."""

import json
from pathlib import Path
import numpy as np
from .encounter_fractions import DONORS
from .parallel_reductions import parents
from .science import evidence, verdict

DATA = (
    Path(__file__).resolve().parents[1]
    / "quantum/electron_current/collision_light/response/distorted_return/data/grafe-integrals.json"
)
BOHR_ANGSTROM = 0.529177210544


def study():
    packets, hashes = parents(
        (
            "hydrogen-forecast-integral",
            "hydrogen-encounter-threshold",
            "hydrogen-encounter-spectrum",
        ),
        revision_group=lambda p: (
            "waves" if "atom" in p else "clock" if "family" in p else "access"
        ),
    )
    trials = []
    waves = {}
    for p, f in packets:
        if "atom" in p:
            a = f["integrated-excitation.json"]
            if (
                a["units"] != "a0^2"
                or str(a["atom"]) != p["atom"]
                or a["energy"] != float(p["energy"])
            ):
                raise ValueError("Wrong integrated wave")
            waves[p["atom"], p["energy"]] = a["values"]
        elif "family" in p:
            if p["family"] != "lyman-alpha":
                raise ValueError("Wrong collision clock")
            trials.extend(
                ("clock/" + t["donor"], t)
                for t in f["encounter-spectrum.json"]["trials"]
                if t["central"] == [160, 160]
            )
        else:
            trials.extend(
                (
                    f"{p['kind']}/{p['ell']}/{t['radius']:.8g}/{t['donor']}/{t['sign']}",
                    t,
                )
                for t in f["encounter-threshold.json"]["trials"]
                if t["protected"] == [246, 246]
            )
    if (
        len(set(k for k, t in trials)) != 11
        or len(trials) != 11
        or set(waves) != {(a, e) for a in ("34", "36") for e in ("30", "40")}
    ):
        raise ValueError("Missing a frozen candidate or incident calculation")
    src = json.loads(DATA.read_text())
    points = {r["energy_eV"]: r["angstrom2"] for r in src["points"]}
    panels = {}
    for (atom, e), values in waves.items():
        laws = [
            ("bare", DONORS[0], 0.0),
            *(("active/" + d, d, 1.0) for d in DONORS),
            *((k, t["donor"], t["fractions"][e]) for k, t in trials),
        ]
        rows = {}
        for name, donor, g in laws:

            def at(n):
                b = np.array(values[n]["bare"])
                return (b + g * (np.array(values[n][donor]) - b)) * BOHR_ANGSTROM**2

            y, z = at("256"), at("128")
            rows[name] = dict(
                orbital_angstrom2=y.tolist(),
                mesh_change_angstrom2=(y - z).tolist(),
                sum_minus_plotted_angstrom2=y[2] - points[int(e)],
            )
        panels[atom + "@" + e] = rows
    return dict(inputs=hashes, measurements=src, panels=panels)


if __name__ == "__main__":
    evidence("grafe-integrated", study())
    verdict("diagnostic")
