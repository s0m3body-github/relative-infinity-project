"""Replay the one-calibration return on the original instruments and resolved orbitals."""

from functools import cache
from pathlib import Path
from statistics import median

from simulator.comparison import Reading, paired_report
from ... import readout, records
from .. import experiment, mixture, original, redistribution
from . import compact, transfer

HERE = Path(__file__).parent
WILLIAMS = "https://doi.org/10.1088/0022-3700/14/7/014"
METHOD = (
    "Median of the 25 increasing-branch rotations at 100 eV; "
    "one coefficient multiplying the squared finite target overlap at every energy."
)
PROFILES = {"charge": compact.charge_angle, "orbital": compact.orbital_angle}


@cache
def calibration(path=transfer.TARGET):
    rows = compact.calibration_roots(path)
    return {
        k: median(r[k] for r in rows)
        for k in ("lower", "observed", "upper", "pixel_lower", "pixel_upper")
    }


@cache
def model_run(path=transfer.TARGET, profile="charge"):
    run = readout.archive(path)
    alpha = calibration(path)["observed"]
    return transfer.transform(
        run, {e: PROFILES[profile](run, alpha, e) for e in map(float, run["partials"])}
    )


@cache
def predict(energy, angle, path=transfer.TARGET, profile="charge"):
    return readout.intensities(model_run(path, profile), energy, angle)


def training_record():
    return dict(redistribution.training_record(), method=METHOD)


@cache
def _modes():
    return transfer.directions(readout.archive(transfer.TARGET))


def bands(points, observable, profile):
    run = readout.archive(transfer.TARGET)
    return calibration_bands(
        points, observable, run, calibration(), _modes(), PROFILES[profile]
    )


def calibration_bands(points, observable, run, cal, modes, energy_angle):
    result = []
    for p in points:
        e, a = (int(s.split()[0]) for s in p["setting"].split(", "))
        curve = transfer.curve(run, e, a, "excitation", modes)
        elastic = readout.intensities(run, e, a)["elastic"]
        row = dict(setting=p["setting"])
        for key, lo, hi in (
            ("bars", "lower", "upper"),
            ("pixels", "pixel_lower", "pixel_upper"),
        ):
            low, high = curve.envelope(
                energy_angle(run, cal[lo], e), energy_angle(run, cal[hi], e)
            )
            if observable == "ratio":
                low, high = elastic / high, elastic / low
            tol = (3 if observable == "ratio" else 2) * p["observed_se"]
            row[key] = [low, high]
            row[key + "_inside"] = (
                low >= p["observed"] - tol and high <= p["observed"] + tol
            )
        result.append(row)
    return result


def collision(observable, profile="charge"):
    def predictor(e, a, path):
        return predict(e, a, path, profile)

    r = records.collision(observable, transfer.TARGET, predictor, each_angle=True)
    r["case"] = f"hydrogen-{profile}-return-{observable}"
    r["source"] += ", " + mixture.SOURCE
    r["excitation_calibration"] = training_record()
    r["return_angle_100"] = calibration()
    r["return_envelopes"] = bands(r["comparison"]["points"], observable, profile)
    if observable == "ratio":
        r["molecular_reductions"] = list(
            original.reductions(transfer.TARGET, predictor)
        )
    return r


def orbitals(predictor=predict):
    readings, candidate, reference, groups = [], [], [], []
    for row in records.rows(HERE / "orbitals.csv"):
        angle = int(row["angle_deg"])
        result = predictor(54.4, angle, transfer.TARGET)
        for k, label, channel, cco in (
            ("s1", "2s method 1", "two_s", "cco_s"),
            ("s2", "2s method 2", "two_s", "cco_s"),
            ("p", "2p", "two_p", "cco_p"),
        ):
            if row[k]:
                readings.append(
                    Reading(
                        f"{angle} deg, {label}", float(row[k]), float(row[k + "_se"])
                    )
                )
                groups.append(label)
                candidate.append(result[channel])
                reference.append(float(row[cco]))

    def score(p):
        return records.grouped_score(p, readings, groups, 2, True)

    r = paired_report(
        "hydrogen-charge-return-orbitals",
        ", ".join((WILLIAMS, experiment.OPTICAL, mixture.SOURCE)),
        "Each 54.4 eV Williams orbital reading within two quoted errors, with the two 2s reductions scored separately.",
        "Published coupled-channel optical calculation, Bray, Madison and McCarthy",
        "Bohr radii squared per steradian",
        readings,
        score(candidate),
        score(reference),
        family="Electron–hydrogen collisions",
    )
    return r


def resolved(profile="charge"):
    r = orbitals(lambda e, a, path: predict(e, a, path, profile))
    r["case"] = f"hydrogen-{profile}-return-orbitals"
    r["excitation_calibration"] = training_record()
    return r


def photon():
    r = records.corrected(transfer.TARGET, lambda e, a, p: predict(e, a, p, "orbital"))
    r["case"] = "hydrogen-orbital-return-correlation"
    r["source"] += ", " + mixture.SOURCE
    r["excitation_calibration"] = training_record()
    return r
