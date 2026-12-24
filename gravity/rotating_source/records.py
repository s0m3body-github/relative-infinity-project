"""Published Hanford force measurements and the X-gravity / Y-light comparison."""

import csv
from fractions import Fraction as F
from statistics import fmean

from .model import DATA, certify, nominal
from .packet import decode, encode, packet_bound
from .survey import survey_errors

INITIAL = "https://doi.org/10.1103/PhysRevD.104.082006"
OPTICAL = "https://arxiv.org/abs/2609.01917"
# Table II of the initial experiment, also used to normalize the X-arm ratios in 2020.
PUBLISHED = {2: (19.16, 0.14), 3: (9.06, 0.09)}
FORCE_TOL = F("0.20")  # pN, below each reported force measurement error
TRANSFER_TOL = F("0.02")  # pN, to resolve sub-percent differences in calibration


def rows(filename):
    with (DATA / filename).open(newline="") as stream:
        return list(csv.DictReader(stream))


def survey_degree(h, tolerance):
    for degree, error in survey_errors(h).items():
        if error <= tolerance:
            return degree
    raise ValueError(
        "Neither tested shape description certifies the requested tolerance on the survey box"
    )


def compact(h, tolerance):
    degree = survey_degree(h, tolerance)
    return float(sum(certify(h).partial[degree]) / 2)


def score(predictions, readings, sigmas=None, **extra):
    from simulator.evidence import Score

    errors = [r.standard_error for r in readings] if sigmas is None else sigmas
    pulls = [
        abs(p - r.value) / s
        for p, r, s in zip(predictions, readings, errors, strict=True)
    ]
    return Score(
        predictions,
        max(pulls) <= 2,
        dict(max_abs_pull=max(pulls), within_two=sum(p <= 2 for p in pulls), **extra),
    )


def force_report(h):
    from simulator.evidence import Reading, paired_report

    readings = [
        Reading(
            f"{r['spin_Hz']} turns/s, {r['frequency_Hz']} Hz",
            float(r["force_pN"]),
            float(r["quoted_pN"]),
        )
        for r in rows("forces.csv")
        if int(r["harmonic"]) == h and r["force_pN"]
    ]
    cert = certify(h)
    degree = survey_degree(h, FORCE_TOL)
    return paired_report(
        f"hanford-rotor-{h}f",
        INITIAL,
        "Each amplitude within two reported measurement errors. Survey inputs fixed before scoring.",
        "Published Newtonian extended-body multipole calculation (Table II)",
        "peak pN",
        readings,
        score(
            [float(sum(decode(encode(nominal()), h)) / 2)] * len(readings),
            readings,
            degree=degree,
            unrounded_pN=compact(h, FORCE_TOL),
            nominal_shape_bound_pN=float(cert.error(degree)),
            packet_bound_pN=float(packet_bound(h)),
        ),
        score(
            [PUBLISHED[h][0]] * len(readings), readings, survey_error_pN=PUBLISHED[h][1]
        ),
        family="Laboratory source gravity",
    )


def calibration_rows():
    drives = rows("arm_ratios.csv")
    combined = []
    for r in rows("arm_differences.csv"):
        h, pair = int(r["harmonic"]), int(r["pair"])
        record = dict(
            harmonic=h,
            pair=pair,
            frequency=float(r["frequency_Hz"]),
            observed=float(r["value"]),
            se=float(r["quoted"]),
        )
        for arm in ("gravity", "optical"):
            group = [
                d
                for d in drives
                if d["arm"] == arm
                and int(d["harmonic"]) == h
                and (int(d["run"]) + 1) // 2 == pair
            ]
            if len(group) != 2:
                raise ValueError(
                    f"Incomplete swapped-frequency pair {pair} in {arm} arm"
                )
            record[arm] = fmean(float(d["value"]) for d in group)
            # Upper SD of a mean under arbitrary positive or negative correlation.
            record[arm + "_se_max"] = fmean(float(d["quoted"]) for d in group)
        combined.append(record)
    return combined


def cross_arm_report():
    from simulator.evidence import Reading, paired_report

    data = calibration_rows()
    readings = [
        Reading(f"pair {r['pair']}, {r['frequency']:.4f} Hz", r["observed"], r["se"])
        for r in data
    ]
    predictions, smallest_sd = [], []
    for r in data:
        h = r["harmonic"]
        k = compact(h, TRANSFER_TOL) / PUBLISHED[h][0]
        predictions.append(r["optical"] * (1 - k))
        # The Y-arm reading enters both the measured difference and its prediction.
        smallest_sd.append(r["se"] - abs(1 - k) * r["optical_se_max"])
    if min(smallest_sd) <= 0:
        raise ValueError("No useful lower SD bound for the transferred comparison")
    return paired_report(
        "hanford-gravity-light",
        OPTICAL,
        "Each swapped-pair difference within twice its quoted SD, accounting for shared optical input.",
        "Published Newtonian force and radiation-pressure transfer, common readout gain",
        "optical minus gravity response ratio",
        readings,
        score(predictions, readings, smallest_sd),
        score([0.0] * len(data), readings),
        family="Laboratory source gravity",
    )
