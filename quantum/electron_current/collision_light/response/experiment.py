"""Hydrogen scattering measured as separate counts and as the original six ratios."""

from math import fsum, hypot, isfinite, sqrt
from pathlib import Path

from simulator.comparison import Reading, paired_report
from .. import records

HERE = Path(__file__).parent
COLUMNS = HERE / "data"
F_TARGET = "10s9p8d7f"
D_TARGET = "13s12p11d"
OPTICAL = "https://doi.org/10.1103/PhysRevA.41.5916"
ELASTIC = (
    ("williams", "Williams", "https://doi.org/10.1088/0022-3700/8/13/011"),
    (
        "van_wingerden",
        "van Wingerden et al.",
        "https://doi.org/10.1088/0022-3700/10/7/023",
    ),
)


def amplitude_distance(ratio, edge):
    """Least fractional change of the joint outgoing amplitude to reach a given ratio."""
    root, boundary = sqrt(ratio), sqrt(edge)
    return abs(root - boundary) / (hypot(1, root) * hypot(1, boundary))


def mix_counts(samples):
    """Incoherent incident fluence weights multiply both detected count rates."""
    elastic, excited = [], []
    for n, x, weight in samples:
        if not all(isfinite(v) and v >= 0 for v in (n, x, weight)):
            raise ValueError(
                "Counts and incident weights must be finite and nonnegative"
            )
        elastic.append(n * weight)
        excited.append(x * weight)
    denominator = fsum(excited)
    if denominator <= 0:
        raise ValueError("A ratio requires positive collected excitation")
    return fsum(elastic) / denominator


def elastic_report(path=records.NOMINAL, predictor=None):
    readings, candidate, reference, sources, groups = [], [], [], [], []
    for row in records.rows(HERE / "elastic.csv"):
        energy, angle = int(row["energy_eV"]), int(row["angle_deg"])
        value = (predictor or records.prediction)(energy, angle, path)["elastic"]
        for key, name, source in ELASTIC:
            if row[key]:
                readings.append(
                    Reading(
                        f"{name}, {energy} eV, {angle} deg",
                        float(row[key]),
                        float(row[key + "_se"]),
                    )
                )
                groups.append(f"{name}, {energy} eV")
                candidate.append(value)
                reference.append(float(row["cco"]))
                sources.append(source)

    def score(p):
        return records.grouped_score(p, readings, groups, 2, True)

    r = paired_report(
        "hydrogen-elastic-flux",
        ", ".join([v[2] for v in ELASTIC] + [OPTICAL]),
        "Each published absolute elastic differential cross section within two quoted errors.",
        "Published coupled-channel optical calculation, Bray, Madison and McCarthy",
        "Bohr radii squared per steradian",
        readings,
        score(candidate),
        score(reference),
        family="Electron–hydrogen collisions",
    )
    for p, source in zip(r["comparison"]["points"], sources, strict=True):
        p["source"] = source
        p["standard_source"] = OPTICAL
    return r


def ratio_report(predictor=None):
    from . import original

    path = COLUMNS / "target34.json"
    r = records.collision("ratio", path, predictor)
    r["case"] = "hydrogen-target-ratio"
    for p in r["comparison"]["points"]:
        energy, angle = (int(s.split()[0]) for s in p["setting"].split(", "))
        outgoing = (predictor or records.prediction)(energy, angle, path)
        p.update(elastic=outgoing["elastic"], excitation=outgoing["excitation"])
    r["molecular_reductions"] = list(original.reductions(path, predictor))
    return r


def target_elastic():
    report = elastic_report(COLUMNS / "target34.json")
    report["case"] = "hydrogen-target-elastic-flux"
    return report
