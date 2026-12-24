"""M87 angular-scale posteriors and the separate bright-ring closure measurements."""

from bisect import bisect_right
from collections import defaultdict
from functools import cache, partial
from itertools import pairwise
from math import fsum, hypot
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report, rows

from . import shell

HERE = Path(__file__).parent
JWST = "https://arxiv.org/abs/2611.05486"
EHT = "https://doi.org/10.1051/0004-6361/202451296"
CLOSURE = "https://doi.org/10.1038/s41586-026-11241-9"


class Density:
    """Linear between the published vertices and normalized on their displayed domain."""

    def __init__(self, profile):
        self.x, self.y = zip(*profile, strict=True)
        self.area = [0.0]
        for (a, p), (b, q) in pairwise(profile):
            if a >= b or min(p, q) < 0:
                raise ValueError("Invalid probability profile")
            self.area.append(self.area[-1] + (b - a) * (p + q) / 2)
        self.total = self.area[-1]
        if self.total <= 0:
            raise ValueError("Zero posterior mass")

    def pdf(self, x):
        j = bisect_right(self.x, x) - 1
        if j < 0 or x > self.x[-1]:
            return 0.0
        if j == len(self.x) - 1:
            return self.y[-1] / self.total
        t = (x - self.x[j]) / (self.x[j + 1] - self.x[j])
        return (self.y[j] + t * (self.y[j + 1] - self.y[j])) / self.total

    def cdf(self, x):
        j = bisect_right(self.x, x) - 1
        if j < 0:
            return 0.0
        if j >= len(self.x) - 1:
            return 1.0
        t = x - self.x[j]
        slope = (self.y[j + 1] - self.y[j]) / (self.x[j + 1] - self.x[j])
        return (self.area[j] + t * (self.y[j] + t * slope / 2)) / self.total


def ratio_cdf(star, image, excess):
    scale = 1 + excess
    if scale <= 0:
        return 0.0
    cuts = sorted(
        {*star.x, *(p / scale for p in image.x if star.x[0] < p / scale < star.x[-1])}
    )

    def integrand(x):
        return star.pdf(x) * image.cdf(scale * x)

    # Each integrand segment is at most cubic. Simpson's rule integrates it exactly
    # apart from floating-point arithmetic and transcription of the plotted curves.
    return fsum(
        (b - a) * (integrand(a) + 4 * integrand((a + b) / 2) + integrand(b)) / 6
        for a, b in pairwise(cuts)
    )


def quantile(cdf, p, lo, hi):
    for _ in range(48):
        x = (lo + hi) / 2
        if cdf(x) < p:
            lo = x
        else:
            hi = x
    return (lo + hi) / 2


@cache
def inference():
    curves = defaultdict(list)
    for r in rows(HERE / "profiles.csv"):
        curves[r["profile"]].append(
            (float(r["theta_microas"]), float(r["density_per_microas"]))
        )
    pdfs = {k: Density(v) for k, v in curves.items()}
    star = pdfs["stellar"]
    bound = shell.shadow_band("0.125", "0.001")
    out = {}
    for label, image in pdfs.items():
        result = {
            "area_in_plot": image.total,
            "angular_mode_uas": image.x[image.y.index(max(image.y))],
            "angular_quantiles_16_50_84_uas": [
                quantile(image.cdf, p, image.x[0], image.x[-1])
                for p in (0.16, 0.5, 0.84)
            ],
        }
        if label != "stellar":
            cumulative = partial(ratio_cdf, star, image)
            percentile = partial(
                quantile,
                cumulative,
                lo=image.x[0] / star.x[-1] - 1,
                hi=image.x[-1] / star.x[0] - 1,
            )
            result.update(
                fractional_excess_quantiles=[
                    percentile(p) for p in (0.025, 0.05, 0.16, 0.5, 0.84, 0.95, 0.975)
                ],
                cdf_at_reference=cumulative(0.0),
                cdf_across_trial=[
                    cumulative(float(bound.low)),
                    cumulative(float(bound.high)),
                ],
            )
            if label == "combined":
                loss = 0.01
                result["interval95_with_one_percent_arbitrary_mass"] = [
                    percentile((0.025 - loss) / (1 - loss)),
                    percentile(0.975 / (1 - loss)),
                ]
        out[label] = result
    return out


def late_rings():
    data = rows(HERE / "closure.csv")
    predicted = shell.shadow_band("0.125", "0.001")
    lo, hi = predicted.low, predicted.high
    scale = 3.16
    alpha = 11.0
    result = []
    for r in data:
        row = dict(r)
        for key in ("diameter_uas", "reported_spread_uas"):
            row[key] = float(row[key])
        d = row["diameter_uas"]
        row["reference_minus_observed_uas"] = alpha * scale - d
        row["trial_minus_observed_interval_uas"] = [
            alpha * scale * (1 + float(v)) - d for v in (lo, hi)
        ]
        row["required_reference_alpha"] = d / scale
        row["required_trial_alpha"] = [d / (scale * (1 + float(v))) for v in (hi, lo)]
        result.append(row)
    reference_alpha = 11.5
    witness = {
        "reference_alpha": reference_alpha,
        "trial_alpha": [reference_alpha / (1 + float(v)) for v in (hi, lo)],
        "identical_diameter_uas": reference_alpha * scale,
        "maximum_fractional_half_width_for_disjoint_diameters": float(lo / (2 + lo)),
    }
    return {
        "dates": result,
        "stellar_scale_uas": scale,
        "stellar_error_uas": 0.08,
        "adopted_emission_factor": alpha,
        "emission_factor_error": 0.4,
        "published_calibration_span": [10.67, 12.06],
        "shared_scale_error_uas": hypot(alpha * 0.08, scale * 0.4),
        "calibration_witness": witness,
        "source": CLOSURE,
    }


def report():
    profiles = inference()
    pred = shell.shadow_band("0.125", "0.001")
    lower, upper = float(pred.low), float(pred.high)
    quantiles = profiles["combined"]["fractional_excess_quantiles"]
    val = (lower + upper) / 2
    case = paired_report(
        "m87-ratio-exchange-shadow",
        EHT,
        "The complete finite shadow-size forecast must lie within the central 95% of the displayed angular-scale ratio from the combined 2017/2018 EHT reduction and independent JWST/Keck stellar dynamics, conditional on transferring the emission calibration.",
        "Nonspinning Schwarzschild critical curve",
        "fractional excess over Schwarzschild",
        [Reading("EHT 2017/2018 combined with JWST/Keck", quantiles[3])],
        Score(
            [val],
            quantiles[0] <= lower and upper <= quantiles[-1],
            {"forecast_low": lower, "forecast_high": upper},
        ),
        Score([0.0], quantiles[0] <= 0 <= quantiles[-1], {"forecast_excess": 0.0}),
        family="Black-hole imaging",
    )
    (point,) = case["comparison"]["points"]
    point.update(
        displayed_equal_tail_95=[quantiles[0], quantiles[-1]],
        hajduch_range=[lower, upper],
        hajduch_minus_displayed_median_range=[
            lower - quantiles[3],
            upper - quantiles[3],
        ],
    )
    case.update(
        quantile_probabilities=[0.025, 0.05, 0.16, 0.5, 0.84, 0.95, 0.975],
        published_angular_curves=profiles,
        response_interval=[lower, upper],
        stellar_source=JWST,
        published_2019_stellar_and_gas_excess_68=[[-0.18, 0.16], [0.48, 1.08]],
        late_ring_check=late_rings(),
    )
    return case
