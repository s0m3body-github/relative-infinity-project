"""Check the continuous phase between grid points using Brain's saved count harmonics."""

import argparse
import json
from pathlib import Path
import numpy as np
from .backward_comparison import intervals
from .data import sha
from .encounter_fractions import PANELS
from .surface_exchange import KINDS


def cover(coeff, scale):
    """Cover [-pi,pi] with rejected cells, or report a surviving numerical interval."""
    radius = np.pi / 64
    centres = -np.pi + (1 + 2 * np.arange(64)) * radius
    c0, c1, s1, c2, s2 = coeff.T
    slope = scale * (np.hypot(c1, s1) + 2 * np.hypot(c2, s2))
    pad = 1e-10 * (1 + np.abs(coeff).sum(axis=1))
    rejected = 0
    for level in range(25):
        t = scale[:, None] * centres
        middle = (
            c0[:, None]
            + c1[:, None] * np.cos(t)
            + s1[:, None] * np.sin(t)
            + c2[:, None] * np.cos(2 * t)
            + s2[:, None] * np.sin(2 * t)
        )
        upper = middle + (slope * radius + pad)[:, None]
        possible = (upper >= 0).all(axis=0)
        rejected += int((~possible).sum())
        if not possible.any():
            return dict(excluded=True, cells=rejected, levels=level + 1)
        if level == 24 or (middle[:, possible] >= pad[:, None]).all(axis=0).any():
            return dict(excluded=False, cells=rejected, levels=level + 1)
        radius /= 2
        remaining = centres[possible]
        centres = np.r_[remaining - radius, remaining + radius]


def load_inputs(manifest, directory):
    groups = json.loads(manifest.read_bytes())["groups"]
    loaded = {k: {} for k in KINDS}
    for kind in KINDS:
        core = PANELS | {f"{m}@{e}" for m in ("34", "36") for e in (30, 40)}
        score_id = groups["surface-scores"]["jobs"][f"surface-score-{kind}-core"]
        score = json.loads((directory / (score_id + ".json")).read_bytes())
        assert score["run"]["id"] == score_id and score["run"]["status"] == "completed"
        expected = score["files"]["surface-transfer.json"]["data"]["inputs"]
        for key in sorted(core):
            m, e = key.split("@")
            i = groups["surfaces"]["jobs"][f"surface-{kind}-{m}-{e}"]
            source = directory / (i + ".json")
            if sha(source) != expected[i]:
                raise ValueError(f"Different parent bundle for {i}")
            v = json.loads(source.read_bytes())["files"]["surface-counts.json"]["data"]
            if (v["model"], v["energy"], v["kind"]) != (m, float(e), kind):
                raise ValueError("Unexpected detector label")
            loaded[kind][m, float(e)] = v
    return loaded


def check(panels, band, clock, target):
    rows, scales = [], []
    for (model, energy), v in panels.items():
        if energy == 40:
            continue
        lo, hi = intervals(v["rows"])
        zero = np.asarray(v["zero_values"])
        old = (lo <= zero) & (zero <= hi)
        if energy == 30:
            keep = old
        else:
            keep = np.zeros(len(old), bool)
            keep[v["selections"]["protected"]] = True
            if energy == 54.4:
                idx = np.array(v["selections"]["reference"], dtype=int)
                keep[idx[old[idx]]] = True
        n, d = np.asarray(v["coefficients"][band]).transpose(1, 0, 2)
        constraints = [
            n[keep] - lo[keep, None] * d[keep],
            hi[keep, None] * d[keep] - n[keep],
        ]
        if (model, energy) == (target, 30):
            (j,) = [j for j, r in enumerate(v["rows"]) if r["angle"] == 36]
            constraints.append(
                (v["rows"][j]["data"]["wide_high"] * d[j] - n[j])[None, :]
            )
        coeff = np.concatenate(constraints)
        ratio = np.sqrt((energy - 10.2) / (54.4 - 10.2))
        scale = {"fixed": 1.0, "travel-time": 1 / ratio, "travel-phase": ratio}[clock]
        rows.append(coeff)
        scales.extend([scale] * len(coeff))
    return cover(np.vstack(rows), np.array(scales))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("repo/continuity/suspension-experiments.json"),
    )
    parser.add_argument(
        "--results", type=Path, default=Path("build/brain-compute/results")
    )
    args = parser.parse_args()
    output = {}
    for kind, panels in load_inputs(args.manifest, args.results).items():
        for band in next(iter(panels.values()))["coefficients"]:
            for clock in ("fixed", "travel-time", "travel-phase"):
                output[f"{kind}/{band}/{clock}"] = {
                    m: check(panels, band, clock, m) for m in ("34", "36")
                }
    print(json.dumps(output, indent=2))
