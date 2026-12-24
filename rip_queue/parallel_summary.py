"""Summarize complete parallel experiments with the signed controls and parent hashes."""

import json
from pathlib import Path
import sys
from .data import sha
from .parallel_reductions import parents
from .science import evidence, verdict


def lunar():
    packets, hashes = parents("lunar-joint-profile")
    models = {}
    for p, files in packets:
        d = files["lunar-joint.json"]
        panels = d["panels"]
        entry = {k: v["candidate"]["equal_night_rms_m"] for k, v in panels.items()}
        models.setdefault(p["model"], {}).setdefault(p["resolution"], {})[
            p["setting"]
        ] = dict(
            rms_m=entry,
            passes=max(entry.values()) <= d["limit_m"],
            params=d["parameters"][-2:],
        )
    if len(packets) != 102 or set(models) != {
        "combined",
        "figure",
        "combined_reversed",
    }:
        raise ValueError("Missing lunar settings")
    for m in models.values():
        if any(set(m[r]) != set(range(17)) for r in ("nominal", "fine")):
            raise ValueError("Missing material displacements")
        m["passing_both"] = [
            j for j in range(17) if m["nominal"][j]["passes"] and m["fine"][j]["passes"]
        ]
    evidence("joint-score", dict(models=models, limit_m=0.1, inputs=hashes))
    verdict("diagnostic")


def stanford():
    packets, hashes = parents("stanford-continuous")
    by_strip = {}
    for p, files in packets:
        v = files["enclosure.json"]
        if [r["strip"] for r in v["strips"]] != list(
            range(4 * p["block"], 4 * p["block"] + 4)
        ):
            raise ValueError("Wrong strip")
        by_strip.update({r["strip"]: r for r in v["strips"]})
    if set(by_strip) != set(range(256)):
        raise ValueError("Incomplete Stanford coverage")
    strips = [by_strip[i] for i in range(256)]
    if any(a["delay_s"][1] != b["delay_s"][0] for a, b in zip(strips, strips[1:])):
        raise ValueError("Gap in the apex interval")
    scores = {k: min(r[k] for r in strips) for k in ("two_upper_lower", "three_lower")}
    evidence(
        "joint-score",
        dict(
            **scores,
            excluded_at_two_errors=scores["three_lower"] > 2,
            rectangles=sum(r["boxes"] for r in strips),
            apex_s=[strips[0]["delay_s"][0], strips[-1]["delay_s"][1]],
            x_m=strips[0]["x_m"],
            inputs=hashes
        ),
    )
    verdict("diagnostic")


def summary(extended=False):
    families = {}
    hashes = {}
    for path in sorted(Path("/parents").glob("*.json")):
        d = json.loads(path.read_bytes())
        run = d["run"]
        name = run["recipe"]
        row = d["files"]["joint-score.json"]["data"]
        params = run["parameters"]
        if run["status"] != "completed" or run["id"] != path.stem:
            raise ValueError("Wrong parent identity")
        hashes[run["id"]] = sha(path)
        if name == "cosmic-joint-score":
            record = {
                k: {
                    "pass": v["passes"],
                    "statistic": v.get(
                        "chi2", v.get("signed_measurement_errors", v.get("value"))
                    ),
                }
                for k, v in row["panels"]["candidate"].items()
            }
            record["passes_all_central"] = row["six_central_criteria"]
        elif name == "cloud-joint-score":
            record = row["results"]
        elif name in ("hex-joint-score", "hex-tail-score"):
            record = {
                k: {x: r[x] for x in ("summed", "ratio", "two_s_20")}
                for k, r in row["results"].items()
            }
        elif name == "lunar-profile-summary":
            record = {k: v["passing_both"] for k, v in row["models"].items()}
        elif name == "stanford-geometry-summary":
            record = {k: v for k, v in row.items() if k != "inputs"}
        else:
            raise ValueError("Unknown scientific family")
        families.setdefault(name, []).append(
            dict(source=run["id"], parameters=params, result=record)
        )
    if {k: len(v) for k, v in families.items()} != {
        "lunar-profile-summary": 1,
        "stanford-geometry-summary": 1,
        "cosmic-joint-score": 36,
        "cloud-joint-score": 9,
        "hex-joint-score": 8,
        **({"hex-tail-score": 4} if extended else {}),
    }:
        raise ValueError("Incomplete campaign")
    evidence("campaign-score", dict(families=families, inputs=hashes))
    verdict("diagnostic")


if __name__ == "__main__":
    {
        "lunar": lunar,
        "stanford": stanford,
        "summary": summary,
        "extended": lambda: summary(True),
    }[sys.argv[1]]()
