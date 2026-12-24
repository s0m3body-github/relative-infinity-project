"""Verify the four completed studies and replay their reductions from saved records."""

import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

from rip_queue.parallel_reductions import verified_steps
from . import campaign, instruments, modes, review, solve

ROOTS = {
    "receivers": (
        "957042767c6446a8a299f439f0d7a124",
        "acdd9c01ccdabcd8b21f3507b0efa7e9794103e3f7e9b910708026150b7cdb37",
        289,
    ),
    "refinement": (
        "c516da6829df44b18435cdbf5cc8e6c7",
        "05297f3db8a5f5c192ab4134e5ba89cfa9426e2002180b3f3d07f194e39e9f7c",
        114,
    ),
    "spatial": (
        "b808623e386c441c88d098daae476357",
        "20005250921a1fa76d9cf8b1299da68c4fc6e15936daca2d93abd9f976b1a3de",
        397,
    ),
    "support": (
        "7fd684ee6ccd4ea388a1acbe4eae8069",
        "4e7a5b99e4a232e6a29bee97bf3753da7152587a14285ae8589f638afcd9b3f4",
        341,
    ),
}
FIELD_REV = "008914553e1049eb3322f40537f77beab0373378"
TIMING_REV = "85a6f41a16d64675f44413169db5eb629509bd98"
OUT = Path("build/field-and-observer/followup")


def check_wave(p, w):
    """Check all stored residual samples against the continuum at the recorded motion."""
    series = w["traces"]
    q, u = (np.asarray(series[k]) for k in ("q", "u"))
    t = np.linspace(0, 4, len(q))
    a, v = float(p["radius"]), float(p["speed"])

    def expected(speed):
        return modes.prediction(t, q, u, a, p["power"], speed, p["mode"])

    correct = expected(v)
    wrong = expected(1 if v != 1 else 0.8)
    static = solve.instant(q, p["mode"])
    for k in solve.SENSORS:
        x = np.asarray(series[k])
        e = x - correct[k]
        np.testing.assert_allclose(e, w["residuals"][k], atol=1e-13, rtol=1e-12)
        norm = review.peak(correct[k])
        values = [
            norm,
            review.peak(e),
            review.peak(e) / norm,
            review.peak(x - wrong[k]),
            review.peak(x - static[k]),
        ]
        saved = [
            w[j][k]
            for j in (
                "peaks",
                "errors",
                "relative",
                "wrong_speed_error",
                "instant_error",
            )
        ]
        np.testing.assert_allclose(values, saved, rtol=1e-10, atol=1e-13)


def export_support(panels):
    """Compare the flexible-minus-rigid signal itself across matched resolutions."""
    data = {
        campaign.key(r["params"]): r for _, f in panels for r in f["panel.json"]["rows"]
    }
    rows = []
    for key, r in sorted(data.items()):
        p = r["params"]
        if p["mode"] != "flexible" or p["n"] != 512:
            continue
        rigid = dict(p, mode="supported", omega=0, eta=0)

        def contrast(n):
            flex = data[campaign.key(dict(p, n=n))]
            fixed = data[campaign.key(dict(rigid, n=n))]
            return np.subtract(flex["signed"]["clock"], fixed["signed"]["clock"])

        change = contrast(512)
        norm = data[campaign.key(rigid)]["peaks"]["clock"]
        rows.append(
            dict(
                **p,
                signed_max=change[np.argmax(abs(change))] / norm,
                direct=r["direct_support"]["clock"],
                grid_change=review.peak(change - contrast(256)) / norm,
            )
        )
    with (OUT / "support-contrast.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for eta in (-1, 0, 1):
        group = [r for r in rows if r["eta"] == eta]
        print(
            "coupling",
            eta,
            "median magnitude",
            np.median([abs(r["signed_max"]) for r in group]),
            "median direct",
            np.median([r["direct"] for r in group]),
            "max fractional grid change",
            max(r["grid_change"] / abs(r["signed_max"]) for r in group),
        )


def verify(name):
    job, digest, count = ROOTS[name]
    seen = set()
    revision = TIMING_REV if name == "receivers" else FIELD_REV

    def read(j, h, filename):
        raw = (review.RESULTS / (j + ".json")).read_bytes()
        if sha256(raw).hexdigest() != h or j in seen:
            raise ValueError(f"Changed or repeated evidence {j}")
        seen.add(j)
        d = json.loads(raw)
        run = d["run"]
        if (
            run["id"] != j
            or run["revision"] != revision
            or run["status"] != "completed"
            or not verified_steps(run, d["receipts"])
        ):
            raise ValueError(f"Invalid record {j}")
        return run["parameters"], d["files"][filename + ".json"]["data"]

    if name == "receivers":
        _, result = read(job, digest, "timing")

        def records():
            for j, h in result.pop("inputs").items():
                p, record = read(j, h, "instruments")
                yield p, {"instruments.json": record}

        replay = instruments.reduce_trials(records())
        print(name, "clean common offsets", result["clean_fine"])
    else:
        _, result = read(job, digest, "score")
        panels = []
        largest_difference = 0.0
        for j, h in result.pop("inputs").items():
            params, panel = read(j, h, "panel")
            packets = []
            for parent, expected in panel.pop("inputs").items():
                p, w = read(parent, expected, "wave")
                check_wave(p, w)
                packets.append((p, {"wave.json": w}))
            rebuilt = campaign.assess(name, params["panel"], packets)
            # Only the supplemental fixed-motion comparison recomputes a
            # continuum integral inside a panel. Track floating point drift
            # separately and use the archived panel to replay the final score.
            if name == "support":
                for new, old in zip(rebuilt["rows"], panel["rows"], strict=True):
                    for sensor, value in new["direct_support"].items():
                        recorded = old["direct_support"][sensor]
                        difference = abs(value - recorded)
                        if not difference < 1e-13:
                            raise ValueError(f"Support contrast differs {j} {sensor}")
                        largest_difference = max(largest_difference, difference)
                        new["direct_support"][sensor] = recorded
            if rebuilt != panel:
                raise ValueError(f"Panel differs {j}")
            panels.append((params, {"panel.json": panel}))
        if name == "support":
            print("Maximum direct support difference", largest_difference)
        replay = campaign.combine(name, panels)
        print(name, "integrity", result["integrity"], "all below", result["all_below"])
        if name == "refinement":
            for p, f in panels:
                if p["panel"].startswith("replay"):
                    print(
                        p["panel"],
                        max(r["replay_error"] for r in f["panel.json"]["rows"]),
                    )
    if len(seen) != count or json.loads(json.dumps(replay, allow_nan=False)) != result:
        raise ValueError(f"Final reduction differs for {name}")
    OUT.mkdir(parents=True, exist_ok=True)
    if name == "support":
        export_support(panels)
    (OUT / (name + "-verified.json")).write_text(json.dumps(result, indent=2) + "\n")
    print(name, len(seen), "packets verified and score reproduced")


if __name__ == "__main__":
    for study in sys.argv[1:] or ROOTS:
        verify(study)
