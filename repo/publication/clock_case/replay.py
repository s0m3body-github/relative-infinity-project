"""Check the published numbers from the public root. Optionally refit S2."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from . import independent, optics, tracking, stellar
from ..s2_redshift.replay import score

HERE = Path(__file__).parent
OUTPUT = HERE / "results"


def same(actual, expected):
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError("unexpected record")
        for key in expected:
            same(actual[key], expected[key])
    elif isinstance(expected, float):
        np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=1e-14)
    elif actual != expected:
        raise ValueError((actual, expected))


def rescore(grid, panel):
    key = "correlated" if panel == "correlated" else "flagged" if panel == "flagged" else "primary"
    ref = json.loads((stellar.DATA / f"gr-{key}.json").read_text())
    with gzip.open(stellar.DATA / f"gr-{key}.jsonl.gz", "rt") as source:
        blocks = sorted(map(json.loads, source), key=lambda block: block["block"])
    errors = np.concatenate([block["errors"] for block in blocks])
    if errors.shape != (ref["draws"], len(ref["observed"])):
        raise ValueError("incomplete benchmark")
    for row in grid.values():
        reading = row["refined"] if panel == "refined" else row["s2"][panel]
        residual = np.array(reading["residual"])
        same(float(score(residual, errors)[0]), reading["tail_on_gr_errors"])
        same(float(np.mean(residual[-19:]**2)**.5), reading["velocity_rms_kms"])
        same(float(np.mean(residual[:-19]**2)**.5), reading["sky_rms_mas"])


def refit(key, saved):
    fresh = stellar.run(*key.split("/"))
    for panel in ("primary", "correlated", "flagged", "refined"):
        def get(row):
            return row["refined"] if panel == "refined" else row["s2"][panel]
        a, b = get(fresh), get(saved)
        np.testing.assert_allclose(a["residual"][:-19], b["residual"][:-19], rtol=0, atol=.001)
        np.testing.assert_allclose(a["residual"][-19:], b["residual"][-19:], rtol=0, atol=.1)
        if abs(a["tail_on_gr_errors"] - b["tail_on_gr_errors"]) > .002:
            raise ValueError((key, panel, "tail moved"))
    print("Refitted", key, "on all four panels", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--refit", nargs=2, metavar=("CLOCK", "RULER"))
    modes.add_argument("--all", action="store_true")
    args = parser.parse_args()
    same(tracking.analyze(), json.loads((OUTPUT / "tracking.json").read_text()))
    print("Verified 813 observations and station bounds", flush=True)
    same(independent.compare(), json.loads((OUTPUT / "direct.json").read_text()))
    print("Verified direct ray extrema and rounding sensitivity", flush=True)
    grid = json.loads((OUTPUT / "grid.json").read_text())
    if set(grid) != {f"{c}/{r}" for c in optics.CLOCKS for r in optics.RULERS}:
        raise ValueError("unexpected grid")
    for name, row in grid.items():
        for key, value in optics.summary(*name.split("/")).items():
            same(value, row[key])
        primary = row["s2"]["primary"]
        same(2*row["impact"]*primary["gr_scale_uas"], row["diameter_uas"])
        d = np.abs(np.subtract(primary["residual"], row["refined"]["residual"]))
        same(float(d[:-19].max()), row["max_change_mas"])
        same(float(d[-19:].max()), row["max_change_kms"])
        print(f"{name:18s} {100*row['fractional_excess']:+7.3f}%   {row['inside_24']:2d}/24")
    for panel in ("primary", "correlated", "flagged", "refined"):
        rescore(grid, panel)
    print("Reproduced 12 optical predictions and 48 stellar scores", flush=True)
    if args.refit:
        name = "/".join(args.refit)
        if name not in grid:
            parser.error("Choose an entry in the printed table")
        refit(name, grid[name])
    if args.all:
        for name, saved in grid.items():
            refit(name, saved)


if __name__ == "__main__":
    main()
