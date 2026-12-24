"""Reproduce the optical records, source controls and exact radial certificates."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from ..hydrogen_height.response import signed_envelope
from .records import (
    analysis,
    interpretation,
    repeated_lines,
    repetition_report,
    report,
    series_checks,
)
from .response import (
    blind_tests,
    circular_bound,
    envelopes,
    one_sign_transfers,
    upper_weights,
)


def results():
    old, new = blind_tests()
    a, b = upper_weights(8, 16)
    return {
        "daily_8d": analysis(),
        "transfer": interpretation(),
        "repeated_lines": repeated_lines(),
        "undated_series": series_checks(),
        "measured_cases": [report(), repetition_report()],
        "one_sign_certificate": one_sign_transfers(),
        "previous_blind_profile": old,
        "surviving_blind_profile": new,
        "signed_shape_bounds": {q: envelopes(q) for q in (2, 4, 8)},
        "previous_two_line_bound_at_q4": signed_envelope(4)["upper"],
        "circular_8_16_remainder_at_q2": 2
        * (abs(a) * circular_bound(8, 2) + abs(b) * circular_bound(16, 2)),
    }


def exact(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(type(value))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "results.json").write_text(
        json.dumps(results(), default=exact, indent=2, allow_nan=False) + "\n"
    )
