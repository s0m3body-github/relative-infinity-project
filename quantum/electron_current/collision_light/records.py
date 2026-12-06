"""Published electron and photon records for one Coulomb target; standard-library replay."""

import csv
from collections import defaultdict
from functools import cache
from .readout import DATA, archive, intensities
from gravity.quantum_exchange.hydrogen_source import atom
from quantum.electron_current.radiation import hydrogen, impact
from simulator.comparison import Reading, Score, paired_report

NOMINAL = DATA / "nominal.json"
STOKES = "https://doi.org/10.1088/0953-4075/37/9/010"
CORRECTION = "https://doi.org/10.1088/0953-4075/39/20/C01"


def rows(path):
    with path.open(newline="") as fp:
        return list(csv.DictReader(fp))


@cache
def prediction(energy, angle, path=NOMINAL):
    return intensities(archive(path), energy, angle)


def grouped_score(values, readings, groups, tolerance, require_all):
    errors = [
        abs(p - r.value) / r.standard_error
        for p, r in zip(values, readings, strict=True)
    ]
    by_group = defaultdict(list)
    for group, error in zip(groups, errors, strict=True):
        by_group[str(group)].append(error)
    within = {key: sum(e <= tolerance for e in es) for key, es in by_group.items()}
    passed = all(
        n == len(by_group[k]) if require_all else 2 * n >= len(by_group[k])
        for k, n in within.items()
    )
    metrics = {f"within_{key}": num for key, num in within.items()}
    metrics.update(
        within=sum(within.values()),
        total=len(values),
        maximum_quoted_errors=max(errors),
    )
    return Score(values, passed, metrics)


def collision(observable, path=NOMINAL, predictor=None, *, each_angle=False):
    ratio = observable == "ratio"
    if not ratio and observable != "excitation":
        raise ValueError("Choose ratio or excitation")
    data = rows(
        impact.HERE / "data" / ("impact_ratios.csv" if ratio else "impact_angles.csv")
    )
    groups = [int(row["energy_eV"]) for row in data]
    angles = [int(row["angle_deg"]) for row in data]
    readings = [
        Reading(f"{e} eV, {a} deg", float(r["observed"]), float(r["quoted"]))
        for r, e, a in zip(data, groups, angles)
    ]

    def score(p):
        return grouped_score(
            p, readings, groups, 3 if ratio else 2, ratio or each_angle
        )

    return paired_report(
        "hydrogen-exchange-ratio" if ratio else "hydrogen-exchange-angle",
        ", ".join((impact.SOURCES[1 if ratio else 0], impact.SOURCES[2])),
        (
            "Every elastic to n=2 ratio within three quoted errors."
            if ratio
            else (
                "Every absolute n=2 differential cross section within two quoted errors."
                if each_angle
                else "At least half of each energy series within two quoted errors."
            )
        ),
        "Published coupled-channel optical calculation, Bray, Madison and McCarthy",
        "elastic / summed n=2" if ratio else "Bohr radii squared per steradian",
        readings,
        score(
            [
                (predictor or prediction)(e, a, path)[observable]
                for e, a in zip(groups, angles)
            ]
        ),
        score([float(r["cco"]) for r in data]),
        family="Electron–hydrogen collisions",
    )


def lifetime_ns(target):
    gap = target["energies"][2] - target["energies"][0]
    rate = (
        (4 / 9)
        * gap**3
        * target["dipole"] ** 2
        * float(hydrogen.MU * atom.C**2 * atom.ALPHA**5 / atom.HBAR)
    )
    return 1e9 / rate


def lifetime(path=NOMINAL):
    data = list(hydrogen.width_records())
    readings = [
        Reading(r["campaign"], float(r["observed_ns"]), float(r["quoted_ns"]))
        for r in data
    ]

    def score(p):
        return grouped_score(p, readings, ["2p"] * len(p), 2, True)

    return paired_report(
        "hydrogen-exchange-lifetime",
        ", ".join(r["source"] for r in data),
        "Ordinary 2p lifetime within two quoted errors in every campaign.",
        "Nonrelativistic hydrogenic E1 with analytic Coulomb wavefunctions",
        "ns",
        readings,
        score([lifetime_ns(archive(path)["target"])] * len(data)),
        score([float(r["length_ns"]) for r in data]),
        family="Atomic radiation",
    )


def stokes(path=NOMINAL, predictor=None):
    data = rows(DATA / "stokes_2004.csv")
    ccc = {int(r["angle"]): r for r in rows(DATA / "ccc_2004.csv")}
    readings = []
    groups = []
    proposed = []
    standard = []
    for r in data:
        a = int(r["angle"])
        v = (predictor or prediction)(54.4, a, path)
        for k in ("p1", "p2", "p3"):
            groups.append(k)
            readings.append(Reading(f"{a} deg, {k}", float(r[k]), float(r["se_" + k])))
            proposed.append(v[k])
            standard.append(float(ccc[a][k]))

    # Both theories use the same nominal beam angle and the authors' reduced parameters.
    def score(p):
        return grouped_score(p, readings, groups, 2, True)

    return paired_report(
        "deuterium-impact-photon-stokes",
        STOKES,
        "All three reduced Stokes components at each of nine angles within two quoted errors.",
        "Published 70-state convergent close coupling, curves in Figs. 5–7",
        "reduced Stokes parameter",
        readings,
        score(proposed),
        score(standard),
        family="Electron–atom coincidences",
    )


def corrected(path=NOMINAL, predictor=None):
    data = rows(DATA / "correlations_2006.csv")
    groups = [r["parameter"] for r in data]
    readings = [
        Reading(f"{r['angle']} deg, {k}", float(r["value"]), float(r["quoted"]))
        for r, k in zip(data, groups)
    ]

    def score(p):
        return grouped_score(p, readings, groups, 2, True)

    return paired_report(
        "hydrogen-impact-photon-correlation",
        CORRECTION,
        "Every angular correlation parameter within two plotted error bars on the published corrected figure.",
        "Published propagating exterior complex scaling, curve in corrected Fig. 1",
        "normalized correlation",
        readings,
        score(
            [(predictor or prediction)(54.4, int(r["angle"]), path)[k] for r, k in zip(data, groups)]
        ),
        score([float(r["pecs"]) for r in data]),
        family="Electron–atom coincidences",
    )


def detector_stokes(p1, p2, p3):
    """Invert the finite 28 degree photon-cone calibration in Gradziel–O'Neill Eq. (11)."""
    from math import sqrt

    raw1 = (9 * p1 + 3) / (25.72 + 2.808 * p1)
    denominator = 3 - 0.936 * raw1
    return (
        raw1,
        p2 * denominator / (6.295 * sqrt(2)),
        7 * p3 * denominator / (18.59 * sqrt(2)),
    )
