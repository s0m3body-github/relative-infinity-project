"""Audit saved collision checkpoints without solving a scattering problem.

Run with the collision environment and one BLAS thread. Only the inventory in
build/ is written. A partial set never contributes a total spin asymmetry.
"""

if __name__ == "__main__":
    from simulator.job_budget import enter

    enter(exclusive=True)


import argparse
from collections import Counter
import hashlib
import json
from math import fsum, isclose, isfinite, pi
from pathlib import Path

import numpy as np

from ... import generate, readout, records, scattering
from .. import mixture
from ..angular_exchange import heldout, primary
from ..pair_contact import figure
from ..separated_pair import phase
from ..spectral_target import reduce, solve
from . import spin


STUDY = Path(__file__).parent
WORK = Path("build/hydrogen-distorted-return")
CENTRES = (57.0, 77.0, 107.0, 147.0, 197.0)
EDGES = (55.4, 58.6)
HISTORICAL = (16.5, 19.6, 50.0, 54.0, 54.4, 55.0, 100.0, 200.0)
FIELDS = {
    "channel": HISTORICAL,
    "ground": (16.5, 50.0, 54.4, 100.0),
    "standing": (16.5, 50.0, 54.4, 100.0),
    "fine": (16.5, 54.4, 100.0),
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def json_value(path):
    def invalid(value):
        raise ValueError(f"Nonfinite JSON value {value}")

    return json.loads(path.read_bytes(), parse_constant=invalid)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def open_labels(energy, angular):
    available = generate.TARGET[0].energy + energy / readout.HARTREE_EV
    return [
        (a, j)
        for a, j in scattering.channel_list(generate.TARGET, angular)
        if generate.TARGET[a].energy < available
    ]


def read_sector(path, energy, angular):
    row = json_value(path)
    require(row["energy"] == energy and row["J"] == angular, "Energy or J mismatch")
    columns = row["open"]
    labels = open_labels(energy, angular)
    require(all(len(c) == 5 for c in columns), "Unrecognised open column")
    require(
        [tuple(c[:2]) for c in columns] == labels, "Incorrect channel list or order"
    )
    require(labels[0] == (0, angular), "Missing incident channel")
    require(
        all(len(z) == 2 and all(map(isfinite, z)) for c in columns for z in c[2:]),
        "Invalid complex amplitude",
    )
    require(
        all(abs(abs(complex(*c[4])) - 1) < 1e-12 for c in columns),
        "Nonunit radial phase",
    )
    visible = sum(a in generate.LOW[1:] for a, j in labels)
    hidden = sum(a not in generate.LOW for a, j in labels)
    require(
        len(row["coupling"]) == visible
        and all(len(v) == hidden and all(map(isfinite, v)) for v in row["coupling"]),
        "Incomplete material coupling matrix",
    )
    defect = max(
        abs(fsum(abs(complex(*c[i])) ** 2 for c in columns) - 1) for i in (2, 3)
    )
    require(
        defect < 2e-6
        and abs(defect - row["defect"]) < 1e-12
        and row["original_column_difference"] is None,
        "Flux or source convention mismatch",
    )
    weight = pi * (2 * angular + 1) / (2 * energy / readout.HARTREE_EV)
    ion = [
        weight
        * fsum(
            abs(complex(*c[i])) ** 2
            for c in columns
            if generate.TARGET[c[0]].energy > 0
        )
        for i in (2, 3)
    ]
    return defect, ion


def audit_group(folder, energy, hashes):
    missing, invalid, values, defects = [], {}, [], []
    for angular in range(113):
        file = folder / f"{energy}-{angular}.json"
        if not file.exists():
            missing.append(angular)
            continue
        hashes[str(file)] = digest(file)
        try:
            defect, pair = read_sector(file, energy, angular)
        except (ValueError, KeyError, TypeError, IndexError, OSError) as exc:
            invalid[angular] = str(exc)
            continue
        values.append(pair)
        defects.append(defect)
    out = dict(
        valid=len(values),
        missing=missing,
        invalid=invalid,
        maximum_flux_defect=max(defects, default=None),
    )
    if len(values) == 113:
        s, t = map(fsum, zip(*values, strict=True))
        out["incident_columns_before_extra_exchange"] = dict(
            singlet_bohr2=s, triplet_bohr2=t, asymmetry=spin.asymmetry(s, t)
        )
    return out


def check_cache(path, energy):
    """Read every compressed member, checking its CRC, dimensions and basis."""
    maximum = 0.0
    with np.load(path, allow_pickle=False) as cache:
        names = {
            f"J{j}S{s}{field}"
            for j in range(113)
            for s in (0, 1)
            for field in ("D", "V")
        }
        require(
            set(cache.files) == names and len(cache.files) == len(names),
            "Missing eigensystem",
        )
        for j in range(113):
            dim = len(open_labels(energy, j)) - 1
            for s in (0, 1):
                prefix = f"J{j}S{s}"
                eigen, vectors = cache[prefix + "D"], cache[prefix + "V"]
                require(
                    eigen.shape == (dim,) and vectors.shape == (dim, dim),
                    "Wrong eigensystem size",
                )
                require(
                    np.isfinite(eigen).all()
                    and np.isfinite(vectors).all()
                    and (eigen >= 0).all()
                    and (np.diff(eigen) >= 0).all(),
                    "Invalid eigenproblem",
                )
                err = np.max(abs(vectors.conj().T @ vectors - np.eye(dim)))
                maximum = max(maximum, float(err))
    require(maximum < 1e-10, "Nonorthonormal saved eigenvectors")
    return maximum


def audit_outputs(count, data, hashes):
    results = []
    for field, energies in FIELDS.items():
        if field != "channel" and count != 34:
            continue
        for energy in energies:
            file = data / f"n{count}-{energy:g}-{field}.json"
            tag = "r12-a10" if field == "fine" else "r8-a6"
            cache = WORK / field / f"kernel-{count}-{energy:g}-d1-{tag}.npz"
            row = dict(target=count, field=field, energy=energy)
            doc = json_value(file)
            require(
                doc["states"] == count and doc["energy"] == energy,
                f"Wrong reduction {file}",
            )
            expected = (
                {"distorted", "transferred"} if field == "channel" else {"distorted"}
            )
            require(set(doc["laws"]) == expected, f"Incomplete readings {file}")
            if energy == 16.5:
                angles = {r["angle_deg"] for r in figure.readings()} | set(
                    range(20, 141, 20)
                )
            else:
                _, angles = reduce.angle_sets(energy)
            for result in doc["laws"].values():
                require(
                    result["flux_error"] < 2e-6
                    and result["low_state_crosscheck"] < 1e-10,
                    f"Detector or flux check failed in {file}",
                )
                require(
                    set(map(int, result["low"])) == angles
                    and all(
                        isfinite(x) for v in result["low"].values() for x in v.values()
                    ),
                    f"Missing or nonfinite detector readout in {file}",
                )
                if energy in (50, 54.4, 55, 100, 200):
                    require(
                        all(
                            result["light"][key]
                            for key in ("models", "integrated", "populations")
                        ),
                        f"Missing photon detector in {file}",
                    )
            row["cache_maximum_orthonormality_defect"] = check_cache(cache, energy)
            row["maximum_flux_defect"] = max(
                v["flux_error"] for v in doc["laws"].values()
            )
            hashes[str(file)], hashes[str(cache)] = digest(file), digest(cache)
            results.append(row)
    return results


def saved_checks(data, hashes):
    inputs = list(mixture.measurements())
    fits = {}
    for field in FIELDS:
        file = data / f"fit-{field}.json"
        fit = json_value(file)
        require(
            fit["field"] == field and fit["training"] == inputs, "Changed training rows"
        )
        for label in ("coarse", "primary"):
            block = fit[label]
            require(
                len(block["signed_bars"]) == len(inputs)
                and isclose(
                    fsum(z * z for z in block["signed_bars"]),
                    block["objective"],
                    abs_tol=1e-8,
                ),
                "The saved calibration objective disagrees with its individual residuals",
            )
        hashes[str(file)] = digest(file)
        fits[field] = fit["primary"]["strength"]
    n34 = lambda e: json_value(data / f"n34-{e:g}-channel.json")["laws"]["distorted"][
        "low"
    ]
    counts = n34(50)
    reserved = list(heldout.observations())
    passed = sum(
        2 * r["lower"] - r["observed"]
        <= counts[str(r["angle_deg"])]["excitation"]
        <= 2 * r["upper"] - r["observed"]
        for r in reserved
    )
    backward = next(r for r in primary.points("summed") if r.angle == 100)
    nominal = n34(54.4)["100"]["excitation"]
    bound_path = data / "bounds.json"
    bounds = json_value(bound_path)
    common = bounds["backward_sum"]
    independent = bounds["independent_spins"]["backward"]
    require(
        common[0] <= nominal <= common[1]
        and independent["range"][0] <= common[0]
        and common[1] <= independent["range"][1]
        and abs(independent["diagonal_check"] - nominal) < 1e-13,
        "The two stored enclosures disagree with the direct detector",
    )
    for record in bounds["direct_checks"].values():
        require(
            all(v["maximum"] < 1e-10 and v["flux"] < 2e-6 for v in record),
            "Failed detector check",
        )
    hashes[str(bound_path)] = digest(bound_path)
    phase_panel = phase.measured_panel("recovery", n34(16.5))
    return dict(
        training_rows=len(inputs),
        fitted_strengths=fits,
        reserved_50_eV=[passed, len(reserved)],
        phase_16_eV=dict(
            finite=phase_panel["metrics"], wang=phase_panel["standard"]["metrics"]
        ),
        backward_54_eV=dict(
            value=nominal,
            observed=backward.observed,
            printed_width=backward.two_sd,
            reference=backward.reference,
            common_strength_range=common,
            independent_spin_range=independent["range"],
        ),
    )


def inventory():
    data = STUDY / "data"
    hashes, groups, outputs = {}, {}, []
    for count in (12, 34, 36):
        folder = WORK / "collision" / f"n{count}-r40"
        generate.initialize(solve.configuration(count, 40, folder))
        energies = sorted(CENTRES + (EDGES if count == 34 else ()))
        groups[str(count)] = {str(e): audit_group(folder, e, hashes) for e in energies}
        for energy in energies:
            cache = WORK / "channel" / f"kernel-{count}-{energy:g}-d1-r8-a6.npz"
            if cache.is_file():
                groups[str(count)][str(energy)]["ion_kernel_orthonormality_defect"] = (
                    check_cache(cache, energy)
                )
                hashes[str(cache)] = digest(cache)
        outputs.extend(audit_outputs(count, data, hashes))
    saved = saved_checks(data, hashes)
    table = data / "bray1992-table2.csv"
    entries = records.rows(table)
    labels = [
        (j, s, a, k)
        for j in range(5)
        for s in (0, 1)
        for a, k in [("1s", j), ("2s", j), ("2p", j + 1)]
        + ([("2p", j - 1)] if j else [])
    ]
    require(
        Counter(
            (int(r["J"]), int(r["spin"]), r["target"], int(r["j"])) for r in entries
        )
        == Counter(labels),
        "Incomplete partial-wave transcription",
    )
    spin_table = data / "fletcher-spin.csv"
    spin_rows = records.rows(spin_table)
    require(
        tuple(float(r["energy_eV"]) for r in spin_rows) == CENTRES
        and all(float(r["beam_fwhm_eV"]) == 3.2 for r in spin_rows),
        "Wrong retained Fletcher settings",
    )
    for file in (table, spin_table, WORK / "fletcher-table-v.png"):
        hashes[str(file)] = digest(file)
    checkpoints = [g for by_energy in groups.values() for g in by_energy.values()]
    relative_hashes = {
        str(Path(k).resolve().relative_to(Path.cwd())): v for k, v in hashes.items()
    }
    return dict(
        planned_sectors=113 * len(checkpoints),
        validated_sectors=sum(g["valid"] for g in checkpoints),
        complete_groups=sum(g["valid"] == 113 for g in checkpoints),
        groups=groups,
        detector_reductions=outputs,
        saved_measurements=saved,
        sha256=relative_hashes,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=WORK / "current-inventory.json")
    args = parser.parse_args()
    result = inventory()
    generate.save_json(args.out, result)
    print(
        f"{result['validated_sectors']}/{result['planned_sectors']} validated sectors, "
        f"{result['complete_groups']} complete energy groups, {len(result['detector_reductions'])} detector files"
    )
