"""Lower et al. original detector reductions, Tables 1, 2 and 6 and Eq. (2)."""

from decimal import Decimal
from math import sqrt
from .. import records
from ...radiation import impact
from .experiment import HERE

LABELS = ("present", "lloyd", "external")


def molecular_factor(delta, atom_to_molecule):
    if not 0 < delta <= 1 or not atom_to_molecule > 0:
        raise ValueError(
            "A positive dissociation fraction and elastic cross-section ratio are required"
        )
    return 1 + (1 - delta) / (sqrt(2) * delta * atom_to_molecule)


def dissociation(raw_elastic_to_excited, target_ratio, atom_to_molecule):
    if not 0 < target_ratio <= raw_elastic_to_excited or not atom_to_molecule > 0:
        raise ValueError(
            "The corrected atomic ratio cannot exceed the total elastic peak ratio"
        )
    return 1 / (
        1 + sqrt(2) * atom_to_molecule * (raw_elastic_to_excited / target_ratio - 1)
    )


def published():
    lower = records.rows(HERE / "original.csv")
    optical = records.rows(impact.HERE / "data/impact_ratios.csv")
    for a, b in zip(lower, optical, strict=True):
        if any(
            Decimal(a[k]) != Decimal(b[q])
            for k, q in (
                ("energy_eV", "energy_eV"),
                ("angle_deg", "angle_deg"),
                ("weighted", "observed"),
                ("weighted_error", "quoted"),
            )
        ):
            raise ValueError("The 1987 measured protocol and 1990 transcription differ")
        yield a, b


def historical():
    rows = []
    for a, b in published():
        obs, err = Decimal(a["weighted"]), Decimal(a["weighted_error"])
        old, new = Decimal(a["cco_1987"]), Decimal(b["cco"])
        rows.append(
            dict(
                energy_eV=int(a["energy_eV"]),
                angle_deg=int(a["angle_deg"]),
                reference_1987=float(old),
                reference_1990=float(new),
                reference_1987_inside=abs(old - obs) <= 3 * err,
                reference_1990_inside=abs(new - obs) <= 3 * err,
            )
        )
    return rows


def reductions(path, predictor=None):
    for a, b in published():
        energy, angle = int(a["energy_eV"]), int(a["angle_deg"])
        prediction = (predictor or records.prediction)(energy, angle, path)["ratio"]
        for label in LABELS:
            obs, err = Decimal(a[label]), Decimal(a[label + "_error"])
            new = Decimal(b["cco"])
            yield dict(
                energy_eV=energy,
                angle_deg=angle,
                calibration=label,
                observed=float(obs),
                quoted=float(err),
                candidate=prediction,
                reference_1987=float(a["cco_1987"]),
                reference_1990=float(new),
                candidate_signed_errors=(prediction - float(obs)) / float(err),
                reference_signed_errors=float((new - obs) / err),
                candidate_inside=abs(Decimal(str(prediction)) - obs) <= 3 * err,
                reference_inside=abs(new - obs) <= 3 * err,
            )
