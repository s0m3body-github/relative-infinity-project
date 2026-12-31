"""Elastic to n=2 ratio at 100 eV on the archived 46-orbital waves and two larger targets."""

import csv
from pathlib import Path
import sys
from quantum.electron_current.collision_light import readout
from . import target_response as t
from .parallel_reductions import parents
from .science import evidence, verdict

ENERGY = 100.0
EXTENDED = ("hydrogen-extended-inner", "hydrogen-extended-outer")
# Each new target contains one archived 46-orbital target as a subset of its counts.
MODELS = {"deep": (13, 12, 11, 10, 6), "seven": (10, 9, 8, 7, 6, 6, 2)}
NESTED = {"deep": "radial", "seven": "angular"}
LADDER = ("hydrogen-ladder100-inner", "hydrogen-ladder100-outer")
MEASURED = Path(readout.__file__).parent / "results" / "measured.csv"
ARCHIVED = {  # response/targets.csv and spectral_target/README.md, 45 and 60 degrees
    "24 nominal": (16.9209131716196, 17.45761387088008),
    "34 seeded": (16.703, 17.042),
}
SUPPORT = (-2, -1, 0, 1, 2)
t.COUNTS.update(MODELS)


def observations():
    rows = []
    with MEASURED.open(newline="") as f:
        for r in csv.DictReader(f):
            if r["case"] == "hydrogen-exchange-ratio" and r["setting"].startswith("100 eV"):
                rows.append(
                    dict(
                        angle=int(r["setting"].split(",")[1].split()[0]),
                        observed=float(r["observed"]),
                        error=float(r["observed_se"]),
                        registered=float(r["hajduch"]),
                        reference=float(r["standard"]),
                    )
                )
    if [r["angle"] for r in rows] != [30, 45, 60]:
        raise ValueError("Changed ratio measurements")
    return rows


def ratio(model):
    packets, hashes = parents(EXTENDED if model in NESTED.values() else LADDER)
    mine = [p for p in packets if p[0]["model"] == model]
    if any(p[0].get("energy", "100") != "100" for p in mine):  # the ladder sectors run at 100 eV only
        raise ValueError("Mixed beam energies")
    packet, worst_flux, _ = t.collision_packet(model, (mine, hashes), ENERGY)
    rows = []
    for r in observations():
        near = {d: readout.intensities(packet, ENERGY, r["angle"] + d) for d in SUPPORT}
        v = near[0]
        support = [near[d]["ratio"] for d in SUPPORT]
        rows.append(
            dict(
                **r,
                prediction=v["ratio"],
                elastic=v["elastic"],
                excitation=v["excitation"],
                two_s=v["two_s"],
                two_p=v["two_p"],
                signed_residual=v["ratio"] - r["observed"],
                residual_in_errors=(v["ratio"] - r["observed"]) / r["error"],
                reference_residual=r["reference"] - r["observed"],
                change_from_registered=v["ratio"] - r["registered"],
                inside_three_errors=abs(v["ratio"] - r["observed"]) <= 3 * r["error"],
                inside_two_errors=abs(v["ratio"] - r["observed"]) <= 2 * r["error"],
                pointwise_support_two_degrees=[min(support), max(support)],
            )
        )
    evidence(
        "ratio",
        dict(
            parameters=dict(model=model),
            target=t.COUNTS[model],
            orbitals=sum(t.COUNTS[model]),
            energy_eV=ENERGY,
            maximum_flux_defect=worst_flux,
            earlier_targets_45_60=ARCHIVED,
            criterion="published weighted average, three quoted errors, as registered",
            readings=rows,
            waves=len(mine),
            inputs={k: hashes[k] for k in sorted(hashes)},
        ),
    )
    verdict("diagnostic" if all(r["inside_three_errors"] for r in rows) else "gap")


if __name__ == "__main__":
    task, model, *rest = sys.argv[1:]
    if task == "sector" and model in MODELS:
        t.run(model, int(rest[0]), ENERGY)
    elif task == "ratio" and model in t.COUNTS:
        ratio(model)
    else:
        raise ValueError("Unknown ladder task")
