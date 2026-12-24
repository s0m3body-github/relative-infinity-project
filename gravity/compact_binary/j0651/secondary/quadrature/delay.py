"""Compare relative eclipse timing to circular light travel and a measured double-lined control."""

import argparse
import json
from math import hypot
from pathlib import Path

from ..orbit import early_clock, forecast, optical_decay
from .diagnostics import circular_eclipse_delay, eccentricity_projection


def run(out):
    geometry = json.loads((out / "roche-geometry.json").read_text())
    bootstrap = json.loads((out / "roche-uncertainty.json").read_text())
    period = early_clock()[1]
    primary = 616.9
    targets = (318.43147, 346.33479)
    delays = [circular_eclipse_delay(period, primary, k) for k in targets]
    reference = json.loads((Path(__file__).parent / "data/css41177.json").read_text())
    css_period = reference["period_days"] * 86400
    css_circular = circular_eclipse_delay(
        css_period,
        reference["primary_amplitude_kms"],
        reference["secondary_amplitude_kms"],
    )
    residual = reference["secondary_delay_s"] - reference["published_circular_delay_s"]
    sd = hypot(reference["secondary_delay_sd_s"], reference["published_circular_sd_s"])
    model = geometry["trials"]["331.1"]["optical"]
    theta = model["theta"]
    rates = optical_decay(theta[9], model["k2"], theta[2], theta[0], theta[1], 0.5)
    rate_ranges = geometry["trials"]["331.1"]["rates"]
    overlap = [
        max(rate_ranges[law][0] for law in ("reference", "candidate")),
        min(rate_ranges[law][1] for law in ("reference", "candidate")),
    ]
    band = forecast()["observed_band_1e12"]
    result = dict(
        j0651=dict(
            fixed_geometry_resolution_1e12=dict(
                half_feedback_prediction_separation=(
                    rates["candidate"] - rates["reference"]
                )
                * 1e12,
                measured_interval_width=band[1] - band[0],
                free_feedback_overlap=overlap,
            ),
            period_s=period,
            primary_kms=primary,
            secondary_targets_kms=list(targets),
            circular_delays_s=delays,
            difference_s=delays[1] - delays[0],
            displacement_equivalent_to_two_kms_s=circular_eclipse_delay(
                period, primary, primary + 2
            ),
            mimicking_e_cos_omega=eccentricity_projection(
                period, delays[1] - delays[0]
            ),
            measured_relative_delay_s=geometry["best"]["theta"][8],
            bootstrap_levels=bootstrap["interval_percentiles"],
            measured_percentiles_s=bootstrap["optical_K2"]["percentiles"][
                "relative_delay_s"
            ],
            rates_at_shared_half_feedback_and_331_1_in_1e12={
                law: v * 1e12 for law, v in rates.items()
            },
        ),
        css41177=dict(
            circular_from_velocities_s=css_circular,
            measured_minus_published_circular_s=residual,
            combined_sd_s=sd,
            standardized_residual=residual / sd,
            e_cos_omega_from_total_delay=eccentricity_projection(
                css_period, reference["secondary_delay_s"]
            ),
            e_cos_omega_after_light_travel=eccentricity_projection(
                css_period, residual
            ),
        ),
    )
    (out / "relative-delay.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args().out)
