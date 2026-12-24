"""Khakoo et al., Fig. 2(a), with the 100 eV detector calibration held fixed."""

from bisect import bisect_right
from functools import cache
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report
from ... import readout, records
from .. import mixture
from ..channel_transfer import compact, measurements, transfer
from . import exchange

HERE = Path(__file__).parent
TARGET = HERE / "data/target34-50.json"
LEFT = (67.5, 305, 542, 774.5, 1009, 1247.5)
RIGHT = (67.5, 306.5, 543, 775, 1010, 1247.5)


def cross_section(x, y):
    weight = (x - 379) / (1275 - 379)
    ticks = [a + (b - a) * weight for a, b in zip(LEFT, RIGHT, strict=True)]
    band = bisect_right(ticks, y) - 1
    if not 0 <= band < 5:
        raise ValueError("Ordinate outside the five calibrated decades")
    return (
        10 ** (-15 - band - (y - ticks[band]) / (ticks[band + 1] - ticks[band]))
        / mixture.A0_CM**2
    )


def observations():
    anchors = [
        (float(r["x"]), float(r["solid_y"]))
        for r in records.rows(HERE / "data/ccc50_trace.csv")
    ]
    for r in records.rows(HERE / "data/mixture50_pixels.csv"):
        x, y, top, bottom = (
            float(r[k]) for k in ("x", "center_y", "upper_bar_y", "lower_bar_y")
        )
        i = bisect_right([v[0] for v in anchors], x)
        if not 0 < i < len(anchors):
            raise ValueError("Cannot interpolate the solid curve outside its anchors")
        (x0, y0), (x1, y1) = anchors[i - 1 : i + 1]
        theory_y = y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        yield dict(
            angle_deg=int(r["angle_deg"]),
            observed=cross_section(x, y),
            lower=cross_section(x, bottom),
            upper=cross_section(x, top),
            standard=cross_section(x, theory_y),
            standard_interval=[
                cross_section(x, theory_y + 6),
                cross_section(x, theory_y - 6),
            ],
            tight_low=2 * cross_section(x, bottom - 2) - cross_section(x, y + 2),
            tight_high=2 * cross_section(x, top + 2) - cross_section(x, y - 2),
            wide_low=2 * cross_section(x, bottom + 2) - cross_section(x, y - 2),
            wide_high=2 * cross_section(x, top - 2) - cross_section(x, y + 2),
        )


@cache
def forecast(angle):
    m = exchange.model(TARGET, "outside", transfer.TARGET)
    return readout.intensities(m, 50, angle)["excitation"]


def panel(case, obs, predictions):

    def score(p):
        z = [mixture.signed_error(v, r) for v, r in zip(p, obs, strict=True)]
        return Score(
            p,
            all(abs(t) <= 2 for t in z),
            dict(
                within=sum(abs(t) <= 2 for t in z),
                total=len(z),
                mean_squared_bar_residual=sum(t * t for t in z) / len(z),
                maximum_quoted_errors=max(map(abs, z)),
            ),
        )

    result = paired_report(
        case,
        mixture.SOURCE,
        "Every 50 eV filled circle within two plotted error bars on the side of the residual.",
        "Published 50 eV convergent close-coupling calculation, Khakoo et al., Fig. 2(a)",
        "Bohr radii squared per steradian",
        [
            Reading(
                f"50 eV, {r['angle_deg']} deg",
                r["observed"],
                (r["upper"] - r["lower"]) / 2,
            )
            for r in obs
        ],
        score(predictions),
        score([r["standard"] for r in obs]),
        family="Electron–hydrogen collisions",
    )
    result["published_reduced_chi_squared"] = {"CCC": 0.51, "DWBA": 7.0}
    for p, r in zip(result["comparison"]["points"], obs, strict=True):
        p.update(
            observed_lower=r["lower"],
            observed_upper=r["upper"],
            standard_trace_range=r["standard_interval"],
            signed_hajduch_bars=mixture.signed_error(p["hajduch"], r),
            signed_standard_bars=mixture.signed_error(p["standard"], r),
            hajduch_pass_for_all_pixel_picks=r["tight_low"]
            <= p["hajduch"]
            <= r["tight_high"],
            hajduch_miss_for_all_pixel_picks=not r["wide_low"]
            <= p["hajduch"]
            <= r["wide_high"],
            standard_pass_for_all_pixel_and_trace_picks=r["tight_low"]
            <= r["standard_interval"][0]
            and r["standard_interval"][1] <= r["tight_high"],
        )
    return result


def report():
    obs = list(observations())
    result = panel("hydrogen-contact-return-50ev", obs, [forecast(r["angle_deg"]) for r in obs])
    result["excitation_calibration"] = measurements.training_record()
    run = readout.archive(TARGET)
    modes = exchange.directions(TARGET, "outside")
    cal = exchange.training(transfer.TARGET, "outside")[0]
    for p, r in zip(result["comparison"]["points"], obs, strict=True):
        curve = transfer.curve(run, 50, r["angle_deg"], "excitation", modes)
        for key, lo, hi in (
            ("bars", "lower", "upper"),
            ("pixels", "pixel_lower", "pixel_upper"),
        ):
            p["prediction_" + key] = list(
                curve.envelope(
                    compact.orbital_angle(run, cal[lo], 50),
                    compact.orbital_angle(run, cal[hi], 50),
                )
            )
    return result
