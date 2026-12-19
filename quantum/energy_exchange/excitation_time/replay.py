"""Replay both optical calculations and check every value in the saved results."""
import json
from math import isclose, isfinite
from pathlib import Path

from . import meter


def compare(actual, expected, path="record"):
    """Permit roundoff across numerical libraries. Reject omitted data and NaNs."""
    if isinstance(expected, dict):
        if not isinstance(actual, dict) or actual.keys() != expected.keys():
            raise AssertionError(f"{path} has different keys")
        for key in expected:
            compare(actual[key], expected[key], f"{path}.{key}")
    elif isinstance(expected, list):
        if not isinstance(actual, list) or len(actual) != len(expected):
            raise AssertionError(f"{path} has a different length")
        for i, (a, b) in enumerate(zip(actual, expected)):
            compare(a, b, f"{path}[{i}]")
    elif not (isfinite(actual) and isclose(actual, expected, rel_tol=1e-7, abs_tol=5e-8)):
        raise AssertionError(f"{path} expected {expected}, got {actual}")


def misses(panels, model):
    return [k for k, row in panels.items() if abs(row[model]["z"]) > 2]


def main():
    panels, peak, chart = meter.replay()
    report = dict(panels=panels, peak=peak)
    output = Path("build/excitation-time")
    output.mkdir(parents=True, exist_ok=True)
    (output / "results.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    (output / "trace.svg").write_text(chart + "\n")
    compare(report, json.loads(Path(__file__).with_name("results.json").read_text()))
    print("Panel   Measured      SE    Forward   Theory   z(fwd)   z(ref)")
    for k, p in panels.items():
        ref = p["published"]
        print(f"{k:>3}   {p['measured']:+9.3f} {p['sem']:7.3f}"
              f" {p['weak_meter']['ratio']:+10.3f} {ref['predicted']:+8.3f}"
              f" {p['exchange']['z']:+8.2f} {ref['z']:+8.2f}")
    for method in ("exchange", "published"):
        print(f"{method} outside two errors: {', '.join(misses(panels, method))}")
    print(f"One nominal pulse, peak {peak['peak']:+.3f}, integral {peak['same_input_window']:+.3f}")
    print(f"Saved record reproduced. Files written to {output}")


if __name__ == "__main__":
    main()
