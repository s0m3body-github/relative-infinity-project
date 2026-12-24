"""Reproduce the geometry bounds, signed measurements and calibration diagnostics."""

import argparse
import csv
from dataclasses import replace
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
from statistics import mean

from . import records
from .model import certify, nominal
from .packet import decoded_moment, encode, packet_bound
from .survey import survey_errors
from .transfer import forecasts


def frequency_matching(gravity, optical):
    """Signed affine coefficient, static Lipschitz and per-run Lipschitz bounds, in Hz."""
    signed = mean(optical) - mean(gravity)
    matched = mean(
        abs(a - b) for a, b in zip(sorted(optical), sorted(gravity), strict=True)
    )
    simultaneous = mean(abs(a - b) for a, b in zip(optical, gravity, strict=True))
    return signed, matched, simultaneous


def decimal_bound(x, upward):
    denominator = 10**9
    scaled = (ceil if upward else floor)(x * denominator)
    whole, part = divmod(abs(scaled), denominator)
    return ("-" if scaled < 0 else "") + f"{whole}.{part:09d}"


def shape_rows():
    s = nominal()
    words = encode(s)
    for h in (2, 3):
        radius = s.pair_radius if h == 2 else s.triple_radius
        cert = certify(h)
        for degree in range(h, len(cert.partial), 2):
            amp = cert.partial[degree]
            vec = cert.vector_error(degree)
            survey = survey_errors(h).get(degree)
            yield dict(
                harmonic=h,
                degree=degree,
                peak_pN=float(sum(amp) / 2),
                nominal_error_max_pN=decimal_bound(cert.error(degree), True),
                box_error_max_pN=(
                    decimal_bound(survey, True) if survey is not None else ""
                ),
                vector_error_min_pN=decimal_bound(vec[0], False),
                vector_error_max_pN=decimal_bound(vec[1], True),
                full_min_pN=decimal_bound(cert.full[0], False),
                full_max_pN=decimal_bound(cert.full[1], True),
                source_moment_kg_mh=float(h * s.slug_mass * radius**h),
                byte=words[h - 2],
                decoded_kg_mh=float(decoded_moment(words, h)),
                packed_error_max_pN=decimal_bound(packet_bound(h), True),
            )


def metrology_rows():
    s = nominal()
    for r in records.rows("survey.csv"):
        key, spread = r["quantity"], F(r["quoted_spread"])
        changes = {}
        for h in (2, 3):

            def at(value):
                c = certify(h, h + 2, replace(s, **{key: value}))
                return float(sum(c.partial[-1]) / 2)

            val = getattr(s, key)
            changes[h] = (at(val + spread) - at(val - spread)) / 2
        yield dict(
            parameter=key,
            step=str(spread),
            unit=r["unit"],
            distribution=r["distribution"],
            signed_change_2f_pN=changes[2],
            signed_change_3f_pN=changes[3],
            fractional_3f_minus_2f=changes[3] / records.compact(3, records.TRANSFER_TOL)
            - changes[2] / records.compact(2, records.TRANSFER_TOL),
        )


def optical_rows():
    runs = records.rows("runs.csv")
    for r in records.calibration_rows():
        h = r["harmonic"]
        published = records.PUBLISHED[h][0]
        coarse = (1 - records.compact(h, records.FORCE_TOL) / published) * r["optical"]
        k = records.compact(h, records.TRANSFER_TOL) / published
        finite = (1 - k) * r["optical"]
        grouped = [x for x in runs if (int(x["run"]) + 1) // 2 == r["pair"]]
        signed, static, live = frequency_matching(
            *[[F(x[f"{arm}{h}_Hz"]) for x in grouped] for arm in ("gravity", "optical")]
        )
        yield dict(
            **r,
            coarser_difference=coarse,
            fine_difference=finite,
            standard_difference=0.0,
            fine_minus_observed=finite - r["observed"],
            standard_minus_observed=-r["observed"],
            fine_minus_standard=finite,
            shared_optical_0p41pct_effect=0.0041 * k * r["optical"],
            residual_sd_lower=r["se"] - abs(1 - k) * r["optical_se_max"],
            residual_sd_upper=r["se"] + abs(1 - k) * r["optical_se_max"],
            signed_frequency_Hz=float(signed),
            static_mismatch_Hz=float(static),
            simultaneous_mismatch_Hz=float(live),
        )


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    signed = []
    for report in (
        records.force_report(2),
        records.force_report(3),
        records.cross_arm_report(),
    ):
        signed.extend(
            dict(case=report["case"], unit=report["comparison"]["unit"], **point)
            for point in report["comparison"]["points"]
        )
    for name, output in (
        ("bounds", shape_rows()),
        ("signed", signed),
        ("optical", optical_rows()),
        ("metrology", metrology_rows()),
        ("force_transfer", forecasts()),
    ):
        rows = list(output)
        with (out / (name + ".csv")).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args().out)
