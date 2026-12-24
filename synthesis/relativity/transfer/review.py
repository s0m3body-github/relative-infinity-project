"""Summarize matched scores, preserving all alternate reductions and disconnected ranges."""

from pathlib import Path
import json
from itertools import groupby

ROOT = Path(__file__).resolve().parents[3]
BUILD = ROOT / "build/causal-parity"
MAIN = "097-lo-hops"


def result(key):
    return json.loads((BUILD / ("transfer-" + key + "-result.json")).read_bytes())


def orientation():
    d = json.loads(
        (ROOT / "build/motion-parity/motion-orientation-result.json").read_bytes()
    )
    summary = {}
    for law, a in d["nominal"].items():
        group = [v for v in d["paired"] if v["law"] == law]
        if len(group) != 102:
            raise ValueError("orientation grid")
        summary[law] = dict(
            count=len(group),
            reversed=sum(v["direction"] < 0 for v in group),
            baseline_changes=sum(bool(v["unstable_baselines"]) for v in group),
            bin_changes=sum(bool(v["unstable_bins"]) for v in group),
            holdout={
                k: {
                    name: sum(v["tables"][k][name] < 0 for v in group)
                    for name in (
                        "minus_other",
                        "minus_single",
                        "minus_symmetric",
                        "power_minus_symmetric",
                    )
                }
                for k in a["scores"]
            },
            nominal={
                k: [a["scores"][MAIN][k][y] for y in ("day", "power")]
                for k in ("single", "panel", "symmetric")
            },
        )
    return summary


def intervals(x):
    out = []
    for yes, indices in groupby(range(len(x)), lambda i: bool(x[i])):
        if yes:
            g = list(indices)
            out.append([g[0] / 200, g[-1] / 200])
    return out


def arrival(d):
    summary = {}
    for model, variants in d["profiles"].items():
        scores = {}
        for i, v in variants.items():
            raw = d["light_speed"][model][i]
            if (
                len(v["distances"]) != 401
                or raw["squared_distance"] != v["distances"][200]
            ):
                raise ValueError("wrong speed grid")
            scores[i] = [x <= raw["threshold"] for x in v["distances"]]
            if intervals(scores[i]) != v["accepted"]:
                raise ValueError("unmatched intervals")
        summary[model] = dict(
            shared=intervals([all(row) for row in zip(*scores.values())]),
            all_calibrations=(
                intervals(
                    [
                        all(
                            any(lo <= i / 200 <= hi for lo, hi in v["sample_all"])
                            for v in variants.values()
                        )
                        for i in range(401)
                    ]
                )
                if model != "zero"
                else None
            ),
        )
    return summary


def images(d):
    out = {}
    for law, p in d["nominal"].items():
        a = [x["tables"][MAIN] for x in d["paired"] if x["law"] == law]
        if len(a) != 102:
            raise ValueError("unpaired images")

        def stronger(x, k, prior):
            return all(x[k][i] < min(x[u][i] for u in prior) for i in (0, 1))

        out[law] = {
            k: dict(
                nominal=[v["day"], v["power"]],
                beats_dipole=sum(stronger(y, k, ["original"]) for y in a),
                beats_both=sum(stronger(y, k, ["original", "round"]) for y in a),
            )
            for k, v in p["tables"][MAIN].items()
        }
    return out


if __name__ == "__main__":
    data = dict(
        orientation=orientation(),
        arrival=arrival(result("arrival")),
        images=images(result("modes")),
    )
    (BUILD / "summary.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
