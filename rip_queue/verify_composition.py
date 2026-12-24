"""Replay the shared-history reductions offline after fetching the four studies."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
from .parallel_reductions import verified_steps

FIELD = "12b327821374ccd8879cc6cbe8b4d100249141eb"
ROOTS = {
    "gw-one-donor": (
        "286e7b2b09584fdd8363f397a479f042",
        "c7e42f27150c67ae561d348607884cd79476d2a9",
        53,
    ),
    "s2-joint": (
        "9ec77db422694009a3b4f736fb0e8d9e",
        "6f997330d1ca25797cc00fa7452d50921e45ed76",
        348,
    ),
    "pulse-baselines": ("f5c081aae6284654bd6578bf9633e799", FIELD, 397),
    "pulse-distance": ("df8c18c741334c5a99491888479fa3b8", FIELD, 199),
}
BASE = Path("build/brain-compute/results")


def compare(x, y, relative=0):
    if isinstance(x, dict):
        if x.keys() != y.keys():
            raise ValueError("Different output keys")
        for key in x:
            if key == "tail" and x[key] != y[key]:
                raise ValueError("Different simulation tail count")
            compare(x[key], y[key], relative)
    elif isinstance(x, (list, float)):
        np.testing.assert_allclose(x, y, rtol=relative, atol=1e-11)
    elif x != y:
        raise ValueError("Different discrete output")


def verify(name):
    job, rev, total = ROOTS[name]
    seen = set()

    def read(i, digest):
        if i in seen:
            raise ValueError("Repeated input")
        seen.add(i)
        raw = (BASE / (i + ".json")).read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError("Bad digest " + i)
        d = json.loads(raw)
        r = d["run"]
        if (
            r["id"] != i
            or r["revision"] != rev
            or r["status"] != "completed"
            or not verified_steps(r, d["receipts"])
        ):
            raise ValueError("Unverified run " + i)
        files = {k: v["data"] for k, v in d["files"].items()}
        if len(files) != 1 or set(r.get("after", [])) != set(
            next(iter(files.values())).get("inputs", {})
        ):
            raise ValueError("Wrong dependencies")
        return r["parameters"], files

    def packets(obj):
        return [read(i, h) for i, h in sorted(obj["inputs"].items())]

    digest = sha256((BASE / (job + ".json")).read_bytes()).hexdigest()
    if (
        name == "gw-one-donor"
        and digest != "883c237b25ebd8bad6bb0d8d98e0ef0aea364bea776ade7dcdfc2d2a8bed641c"
    ):
        raise ValueError("Changed GW170817 packet")
    root = read(job, digest)[1][
        "score.json" if name.startswith("pulse-") else "joint.json"
    ]
    parents = packets(root)
    if name == "gw-one-donor":
        from foundations.local_dynamics.contact_clock.waves import one_donor

        other = one_donor.combine(parents)
        compare(other, {k: v for k, v in root.items() if k != "inputs"})
        notes = root["grid"]
    elif name == "s2-joint":
        from gravity.orbits.s2_redshift import joint

        if sorted(p["case"] for p, _ in parents) != sorted(joint.CASES):
            raise ValueError("Missing or repeated S2 case")
        for p, f in parents:
            panel = f["panel.json"]
            if panel != root["panels"][p["case"]]:
                raise ValueError("Changed orbit panel")
            compare(
                joint.reduce_case(packets(panel)),
                {k: v for k, v in panel.items() if k != "inputs"},
                relative=1.0e-12,
            )
        notes = {
            key: {
                law: {
                    "unresolved": len(m["unresolved"]),
                    "joint": (m["score"] or {}).get("joint"),
                }
                for law, m in panel["fits"].items()
            }
            for key, panel in root["panels"].items()
        }
    else:
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse import (
            distance,
        )

        for p, f in parents:
            panel = f["panel.json"]
            if distance.panel(p["n"], p["material"], packets(panel)) != {
                k: v for k, v in panel.items() if k != "inputs"
            }:
                raise ValueError("Changed receiver panel")
        if distance.combine(name.split("-")[1], parents) != {
            k: v for k, v in root.items() if k != "inputs"
        }:
            raise ValueError("Changed field reduction")
        notes = {
            n: dict(worst_field=v["worst"], clean=v["scores"][distance.CLEAN])
            for n, v in root["levels"].items()
        }
    if len(seen) != total:
        raise ValueError("Wrong packet count")
    return dict(
        study=name, revision=rev, final_sha256=digest, verified=len(seen), summary=notes
    )


if __name__ == "__main__":
    for name in sys.argv[1:] or ROOTS:
        print(json.dumps(verify(name), indent=2, allow_nan=False))
