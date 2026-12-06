"""Excitation DCS from the 1999 H–He mixed-beam measurement, Fig. 2(b)."""

from simulator.comparison import Reading, Score, paired_report
from .. import records
from .experiment import HERE, OPTICAL

SOURCE = "https://doi.org/10.1103/PhysRevLett.82.3980"
A0_CM = 5.29177210544e-9
# Native panel pixels at the 10^-15 ... 10^-20 cm^2/sr major ticks.
LEFT = (73, 309, 543, 776, 1009, 1245)
RIGHT = (73, 309, 543, 775, 1008, 1245)


def cross_section(x, y):
    blend = (x - 1386) / (2280 - 1386)
    ticks = [a + (b - a) * blend for a, b in zip(LEFT, RIGHT, strict=True)]
    i = next(i for i in range(len(ticks) - 1) if ticks[i] <= y <= ticks[i + 1])
    log_cm2 = -15 - i - (y - ticks[i]) / (ticks[i + 1] - ticks[i])
    return 10**log_cm2 / A0_CM**2


def measurements():
    for row in records.rows(HERE / "mixture_pixels.csv"):
        x, y, u, l = (
            int(row[k]) for k in ("x", "center_y", "upper_bar_y", "lower_bar_y")
        )
        obs, upper, lower = (cross_section(x, v) for v in (y, u, l))
        # Two plotted widths define a separate upper and lower acceptance edge.
        # Allow each picked ordinate to vary by two native pixels independently.
        worst_low = 2 * cross_section(x, l - 2) - cross_section(x, y + 2)
        worst_high = 2 * cross_section(x, u + 2) - cross_section(x, y - 2)
        best_low = 2 * cross_section(x, l + 2) - cross_section(x, y - 2)
        best_high = 2 * cross_section(x, u - 2) - cross_section(x, y + 2)
        yield dict(
            angle_deg=int(row["angle_deg"]),
            observed=obs,
            lower=lower,
            upper=upper,
            cco=float(row["cco"]) if row["cco"] else None,
            tight_low=worst_low,
            tight_high=worst_high,
            wide_low=best_low,
            wide_high=best_high,
        )


def signed_error(p, row):
    value = row["observed"]
    width = row["upper"] - value if p >= value else value - row["lower"]
    return (p - value) / width


def older_overlap():
    from ...radiation import impact

    old = {
        int(r["angle_deg"]): r
        for r in records.rows(impact.HERE / "data/impact_angles.csv")
        if int(r["energy_eV"]) == 100
    }
    for r in measurements():
        angle = r["angle_deg"]
        if angle in old:
            obs, err = (float(old[angle][key]) for key in ("observed", "quoted"))
            lo, hi = obs - 2 * err, obs + 2 * err
            yield dict(
                angle_deg=angle,
                older_lower=lo,
                older_upper=hi,
                mixture_lower=2 * r["lower"] - r["observed"],
                mixture_upper=2 * r["upper"] - r["observed"],
                mixture_widest_lower=r["wide_low"],
                mixture_widest_upper=r["wide_high"],
                minimum_gap=max(0.0, lo - r["wide_high"], r["wide_low"] - hi),
            )


def report(path=records.NOMINAL):
    selected = [r for r in measurements() if r["cco"] is not None]
    readings = [
        Reading(
            f"100 eV, {r['angle_deg']} deg",
            r["observed"],
            (r["upper"] - r["lower"]) / 2,
        )
        for r in selected
    ]

    def score(p):
        errors = [abs(signed_error(v, r)) for v, r in zip(p, selected, strict=True)]
        return Score(
            p,
            max(errors) <= 2,
            dict(
                within=sum(e <= 2 for e in errors),
                total=len(p),
                maximum_quoted_errors=max(errors),
            ),
        )

    report = paired_report(
        "hydrogen-mixture-excitation",
        f"{SOURCE}, {OPTICAL}",
        "Every 100 eV mixture point with a tabulated optical reference within two plotted error bars on the side of the residual.",
        "Published coupled-channel optical calculation, Bray, Madison and McCarthy",
        "Bohr radii squared per steradian",
        readings,
        score(
            [
                records.prediction(100, r["angle_deg"], path)["excitation"]
                for r in selected
            ]
        ),
        score([r["cco"] for r in selected]),
        family="Electron–hydrogen collisions",
    )
    report["density_calibration"] = {"energy_eV": 200, "angle_deg": 25}
    for p, r in zip(report["comparison"]["points"], selected, strict=True):
        p.update(
            observed_lower=r["lower"],
            observed_upper=r["upper"],
            source=SOURCE,
            standard_source=OPTICAL,
        )
    return report
