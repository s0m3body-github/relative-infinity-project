"""Recover the allowed orbital intensities from the measured sum and directly measured ratio."""

import json
from math import atan, atan2, cos, hypot, sin, sqrt
from ... import records
from ..angular_exchange import primary
from ..channel_transfer import measurements as older
from . import measurements, model, n3


def bands(total, total_width, ratio, ratio_width):
    """Outer marginals of the printed bands. Their extrema can occur at different corners."""
    low, high = total - total_width, total + total_width
    lo, hi = ratio - ratio_width, ratio + ratio_width
    if low <= 0 or lo < 0:
        raise ValueError("This construction requires positive measured bands")
    return dict(
        two_s=[low * lo / (1 + lo), high * hi / (1 + hi)],
        two_p=[low / (1 + hi), high / (1 + lo)],
    )


def minimum_change(s, p, total, total_width, ratio, ratio_width):
    """Closest permitted pair of amplitude norms, with the detector's spin and speed weights."""
    lo, hi = ratio - ratio_width, ratio + ratio_width
    low, high = total - total_width, total + total_width
    if min(s, p, lo, low, total_width, ratio_width) < 0:
        raise ValueError(
            "The amplitude construction needs nonnegative intensities and widths"
        )
    phi0 = atan2(sqrt(s), sqrt(p))
    phi = max(atan(sqrt(lo)), min(atan(sqrt(hi)), phi0))
    radius = max(sqrt(low), min(sqrt(high), sqrt(s + p) * cos(phi - phi0)))
    ns, np = radius * sin(phi), radius * cos(phi)
    return hypot(ns - sqrt(s), np - sqrt(p)), ns * ns, np * np


def result():
    ratios = {
        int(r["angle_deg"]): r
        for r in records.rows(model.DATA / "williams1981_ratios.csv")
    }
    cco = {int(r["angle_deg"]): r for r in records.rows(older.HERE / "orbitals.csv")}
    pecs = {int(r["angle_deg"]): r for r in records.rows(model.DATA / "pecs54_n2.csv")}
    g = measurements.calibration(34, "coulomb")
    out = []
    for r in primary.points("summed"):
        a = r.angle
        rr = ratios[a]
        ratio, width = (float(rr[k]) for k in ("s_over_p", "s_over_p_2sd"))
        finite = n3.detector(34, "coulomb", g, a)
        p = finite["2p"]
        lower = max(r.observed - r.two_sd - p, (ratio - width) * p)
        upper = min(r.observed + r.two_sd - p, (ratio + width) * p)
        alternatives = {}
        for label, s, pred_p in (
            ("material", finite["2s"], p),
            ("cco", float(cco[a]["cco_s"]), float(cco[a]["cco_p"])),
            ("pecs", float(pecs[a]["2s"]), float(pecs[a]["2p"])),
        ):
            alternatives[label] = dict(
                two_s=s,
                two_p=pred_p,
                summed=s + pred_p,
                ratio=s / pred_p,
                signed_sum_widths=(s + pred_p - r.observed) / r.two_sd,
                signed_ratio_widths=(s / pred_p - ratio) / width,
            )
        alternatives["kingston"] = dict(
            summed=float(rr["kingston_sum"]), ratio=float(rr["kingston_s_over_p"])
        )
        change, s_nearest, p_nearest = minimum_change(
            finite["2s"], p, r.observed, r.two_sd, ratio, width
        )
        out.append(
            dict(
                angle=a,
                sum_observed=r.observed,
                sum_two_sd=r.two_sd,
                ratio_observed=ratio,
                ratio_two_sd=width,
                allowed_marginals=bands(r.observed, r.two_sd, ratio, width),
                allowed_s_at_material_p=[lower, upper] if lower <= upper else None,
                nearest_cross_sections=[s_nearest, p_nearest],
                minimum_relative_amplitude_change=change / sqrt(finite["2s"] + p),
                alternatives=alternatives,
            )
        )
    return out


if __name__ == "__main__":
    (model.DATA / "orbital-bands.json").write_text(
        json.dumps(result(), indent=2) + "\n"
    )
