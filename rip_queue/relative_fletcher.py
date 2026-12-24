"""Transfer the 60 passing columns to the actual Fletcher beam settings."""

import csv
import json
import numpy as np
from quantum.electron_current.collision_light.response.distorted_return import (
    model,
    spin,
)
from quantum.electron_current.collision_light import readout
from . import excitation_donors as donors, excitation_inverse as inv
from .relative_motion import ROOT
from .data import save, sha
from .g_return import jsonable

FILE = ROOT / "fletcher-columns.json"
TABLE = model.DATA / "fletcher-spin.csv"


def prepare():
    from quantum.electron_current.collision_light.response.material_channels import (
        capture,
    )

    result = {}
    for n in (34, 36, 12):
        energies = [57.0, 77.0, 107.0, 147.0, 197.0] + ([55.4, 58.6] if n == 34 else [])
        folder = model.WORK / "collision" / f"n{n}-r40"
        from quantum.electron_current.collision_light.response.spectral_target import (
            solve,
        )
        from quantum.electron_current.collision_light import generate

        generate.initialize(solve.configuration(n, 40, folder))
        data = capture.read_sectors(n, folder, energies, compare_old=False)
        b = inv.beam(donors.INPUT, str(n), 24)
        for e in energies:
            base = model.DATA / f"ion-{n}-{e:g}.json"
            ref = json.loads(base.read_bytes())
            visible = data["visible"]
            positive = {int(a) for a in ref["open_positive_energies_eV"]}
            pool = np.zeros((113, 2))
            ion = np.zeros_like(pool)
            raw = {}
            for j in range(113):
                for a, l, s, t, _ in data["partials"][str(e)][str(j)]["open"]:
                    z = np.array([complex(*s), complex(*t)])
                    if a in visible:
                        for k in (0, 1):
                            raw[j, visible.index(a), l, k] = z[k]
                    else:
                        pool[j] += abs(z) ** 2
                        if a in positive:
                            ion[j] += abs(z) ** 2
            result[f"{n}-{e:g}"] = dict(
                energy=e,
                source=sha(base),
                pool=pool[:25],
                ion=ion,
                start=[[raw[k].real, raw[k].imag] for k in b.det.names],
            )
    save(FILE, jsonable(result))


def score(y, row):
    result = dict(asymmetry=y)
    for k in ("rev", "combined"):
        diff = y - row[k]
        width = (
            row["rev_error"]
            if k == "rev"
            else row["combined_plus" if diff >= 0 else "combined_minus"]
        )
        result[k] = diff / width
    return result


def forecast(fits):
    with TABLE.open() as stream:
        data = {
            r["energy_eV"]: {
                k: float(r[k])
                for k in (
                    "beam_fwhm_eV",
                    "rev",
                    "rev_error",
                    "combined",
                    "combined_minus",
                    "combined_plus",
                    "cco",
                )
            }
            for r in csv.DictReader(stream)
        }
    for row in data.values():
        row["standard"] = score(row["cco"], row)
    runs = {}
    b = inv.beam(donors.INPUT, "34", 24)
    ds = []
    for f in fits:
        dz = np.zeros_like(b.start)
        u, v = np.split(np.asarray(f["x"]), 2)
        dz[: len(u)] = (u + 1j * v) / b.sqrtw[: len(u)]
        ds.append(dz)
    for key, raw in json.loads(FILE.read_bytes()).items():
        source = model.DATA / f"ion-{key}.json"
        if sha(source) != raw["source"]:
            raise ValueError("Different incident reference")
        ref = json.loads(source.read_bytes())["laws"]["incident"]["finite"]
        e = raw["energy"]
        weight = np.pi * (2 * np.arange(113) + 1) * readout.HARTREE_EV / (2 * e)
        ion = np.array(raw["ion"])
        pool = np.array(raw["pool"])
        start = np.array([complex(*v) for v in raw["start"]])
        nominal = weight @ ion
        bare_defect = max(abs(nominal - np.array([ref["singlet"], ref["triplet"]])))
        if bare_defect > 1e-10 or min(pool.ravel()) <= 0:
            raise ArithmeticError("Different ionization counts")
        predictions = []
        for dz in ds:
            delta = np.bincount(
                b.block, (abs(start + dz) ** 2 - abs(start) ** 2)
            ).reshape(25, 2)
            if np.min(pool - delta) < 0:
                predictions.append(None)
                continue
            st = nominal - weight[:25] @ (ion[:25] * delta / pool)
            y = spin.asymmetry(*st)
            predictions.append(
                dict(
                    pair=st,
                    **(
                        score(y, data[f"{e:g}"])
                        if f"{e:g}" in data
                        else dict(asymmetry=y)
                    ),
                )
            )
        runs[key] = dict(predictions=predictions, bare_defect=bare_defect, bare=ref)
    bracket = []
    for group in zip(
        *(runs[f"34-{e}"]["predictions"] for e in ("55.4", "57", "58.6")), strict=True
    ):
        if None in group:
            bracket.append(None)
            continue
        x = spin.asymmetry(
            *(np.array([1.0, 2.0, 1.0]) @ np.array([r["pair"] for r in group]))
        )
        bracket.append(
            dict(
                low=min(t["asymmetry"] for t in group),
                high=max(t["asymmetry"] for t in group),
                sampled=score(x, data["57"]),
            )
        )
    return dict(data=data, runs=runs, bracket=bracket, sha=sha(FILE), source=sha(TABLE))


if __name__ == "__main__":
    prepare()
