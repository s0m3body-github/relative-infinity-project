"""Write the hydrogen seasonal fits, atomic certificates and signed observed residuals."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from clocks.solar_potential.hajduch_yb_solar import MASS_AU, read

from .records import HYPERFINE_1S_HZ, IONIZATION_F0_HZ, NU12, NU26, analysis, report
from .response import (
    blind_profile,
    blind_rydberg,
    cone_certificate,
    equal_shifts,
    hyperfine_interval,
    signed_envelope,
    spectrum,
)

CASES = (
    "hydrogen-optical-season",
    "hydrogen-6p-seasonal-lines",
    "hydrogen-maser-caesium-season",
    "galileo-hydrogen-redshift",
)


def rydberg_swing(anomaly=Fraction(1, 1000)):
    """Predicted aphelion minus perihelion signal for the explicit optically blind interaction."""
    orbit = {
        r["role"]: Fraction(r["range_au"])
        for r in read("earth_sun")
        if r["role"] != "clock"
    }
    du = MASS_AU * (1 / orbit["perihelion"] - 1 / orbit["aphelion"])
    carrier_hz = 813_805_271_445_100
    sensitivity = blind_rydberg(20)
    return sorted(
        anomaly * du * carrier_hz * sensitivity[key]
        for key in ("lower_ratio", "upper_ratio")
    )


def results():
    s = spectrum(4)
    cone = cone_certificate()
    # The measured ionization threshold starts from F=0; remove its binding offset from the centroid.
    ion = IONIZATION_F0_HZ - Fraction(3, 4) * HYPERFINE_1S_HZ
    empirical = []
    for p in (*NU26.values(), 730_690_248_610_790):
        first = (s["two_s"] - s["one_s"]) / NU12
        second = (s["six_p"] - s["two_s"]) / p
        threshold = -s["one_s"] / ion
        empirical.append(
            {
                "nu26": p,
                "weight": float((threshold - first) / (second - first)),
                "energy_fraction": float((NU12 + p) / ion),
            }
        )
    return {
        "measurements": analysis(),
        "single_exponential": s,
        "hyperfine_b4": hyperfine_interval(4),
        "one_sign": {
            "lower": cone["lower_weight"],
            "upper": cone["upper_weight"],
            "nonzero_coefficients": cone["coefficient_counts"],
        },
        "observed_frequency_sensitivity": empirical,
        "signed_envelopes": {b: signed_envelope(b) for b in (2, 4, 8)},
        "signed_counterexample": blind_profile(),
        "rydberg_response": {
            n: {k: float(v) for k, v in blind_rydberg(n).items()} for n in (20, 24)
        },
        "n20_aphelion_minus_perihelion_hz_at_beta_0_001": [
            float(v) for v in rydberg_swing()
        ],
        "five_equal_level_shifts": equal_shifts(
            ((1, 0), (2, 0), (6, 1), (3, 0), (8, 2))
        ),
        "paired_records": [report(name) for name in CASES],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(results(), default=str, indent=2, ensure_ascii=False) + "\n"
    )
