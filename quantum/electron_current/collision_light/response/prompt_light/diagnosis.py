"""Necessary changes to 2s and 2p from the counted light and two complementary angles."""

from math import sqrt
from . import figures, scale, study
from ..angular_exchange import primary
from ..material_channels import measurements, n3


def s_at_p(p, sum_interval, ratio_interval):
    return [
        max(sum_interval[0] - p, ratio_interval[0] * p),
        min(sum_interval[1] - p, ratio_interval[1] * p),
    ]


def bounds(count):
    g = measurements.calibration(count, "mixed")
    ratios = measurements.williams_ratios("s-over-p", "mixed", count, g)["comparison"][
        "points"
    ]
    sums = {pt.angle: pt for pt in primary.points("summed")}
    angles = []
    for a in (80, 100):
        direct = n3.detector(count, "mixed", g, a)
        point = next(p for p in ratios if p["setting"] == f"{a} deg")
        ra = point["observed"]
        dr = 2 * point["observed_se"]  # Williams printed two standard deviations.
        rs = [ra - dr, ra + dr]
        s = sums[a]
        ss = [s.observed - s.two_sd, s.observed + s.two_sd]
        angles.append(
            dict(
                angle=a,
                s=direct["2s"],
                p=direct["2p"],
                sum_interval=ss,
                ratio_interval=rs,
                minimum_s=ss[0] * rs[0] / (1 + rs[0]),
                sum_reference=s.reference,
                ratio_reference=point["standard"],
                reference_in_sum_interval=ss[0] <= s.reference <= ss[1],
                reference_in_ratio_interval=rs[0] <= point["standard"] <= rs[1],
            )
        )
    a = angles[-1]
    s, p = a["s"], a["p"]
    total = a["sum_interval"]
    ratio = a["ratio_interval"]
    q = study.prediction(count, "mixed", g, 54.4)["integrated"]["2p"]
    constraints = {"James": [v / q for v in scale.compatibility()["james_interval"]]}
    for e, r in figures.observations("ratio").items():
        candidate = study.prediction(count, "mixed", g, e)["models"]["spin"]["ratio"]
        constraints[str(e)] = [
            candidate / (2 * r["upper"] - r["observed"]),
            candidate / (2 * r["lower"] - r["observed"]),
        ]
    joint = [
        max(v[0] for v in constraints.values()),
        min(v[1] for v in constraints.values()),
    ]
    pair = dict(
        angles=angles,
        finite_sum=sum(x["s"] + x["p"] for x in angles),
        finite_s=sum(x["s"] for x in angles),
        minimum_measured_s=sum(x["minimum_s"] for x in angles),
        minimum_measured_sum=sum(x["sum_interval"][0] for x in angles),
        sum_reference=sum(x["sum_reference"] for x in angles),
    )
    pair["minimum_norm_fraction"] = (
        sqrt(pair["minimum_measured_sum"] / pair["finite_sum"]) - 1
    )
    return dict(
        count=count,
        preferred_upper_with_aligned_shape=1.04
        * scale.compatibility()["james_interval"][1],
        alternate_upper_with_aligned_shape=1.048
        * 1.04
        * scale.compatibility()["james_interval"][1],
        original_s=s,
        original_p=p,
        sum_interval=total,
        ratio_interval=ratio,
        angle_sum_gain=[(v - s) / p for v in total],
        angle_ratio_gain=[s / p / v for v in reversed(ratio)],
        p_gain_constraints=constraints,
        p_gain_all_light=joint,
        williams_absolute_gain=[
            v / q for v in scale.compatibility()["williams_interval"]
        ],
        s_gain_at_light_endpoints=[
            [val / s for val in s_at_p(p * gain, total, ratio)] for gain in joint
        ],
        pair=pair,
    )


if __name__ == "__main__":
    import json
    from .detector import DATA

    (DATA / "angle-bounds.json").write_text(
        json.dumps({n: bounds(n) for n in (34, 36)}, indent=2, allow_nan=False) + "\n"
    )
