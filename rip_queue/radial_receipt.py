"""Pack signed controls and all selected fits with their original data."""

import json
import numpy as np
from .data import save, sha
from .radial_inputs import ROOT
from .backward_comparison import intervals
from .backward_ladder import values
from .g_return import polarimeter, jsonable
from .phase_transfer import source
from .radial_replay import PROGRAMS
from .radial_phase import summary


def observation(rows, p):
    lo, hi = intervals(rows)
    out = [
        dict(
            angle=r["angle"],
            channel=r["channel"],
            panel=r["panel"],
            observed=r["data"]["observed"],
            bars=r["bars"],
            lower=a,
            upper=b,
            reference=r["reference"],
        )
        for r, a, b in zip(rows, lo, hi, strict=True)
    ]
    for r in p:
        out.append(
            dict(
                angle=r["angle"],
                channel=r["channel"],
                panel="raw polarimeter",
                observed=r["observed"],
                bars=2,
                lower=r["observed"] - 2 * r["sigma"],
                upper=r["observed"] + 2 * r["sigma"],
                reference=r["reference"],
            )
        )
    for r in out:
        r["priority"] = (
            r["reference"] is not None and r["lower"] <= r["reference"] <= r["upper"]
        )
        r["reference_signed"] = (
            None if r["reference"] is None else sign(r, r["reference"])
        )
    return out


def sign(r, v):
    delta = v - r["observed"]
    return delta / (
        r["upper"] - r["observed"] if delta >= 0 else r["observed"] - r["lower"]
    )


def generate(root):
    def read(name):
        return json.loads((root / name).read_bytes())

    inputs = root / "inputs.json"
    d = dict(
        source="2683de1a5a788cc4b8ed8c9f02e9e99346796746",
        parents=read("sources.json"),
        measurements={},
        bare={},
        searches={},
    )
    digest = sha(inputs)
    if (
        d["parents"]["inputs"] != digest
        or read("screened.json")["inputs"] != digest
        or read("coupled.json")["screened_sha256"] != sha(root / "screened.json")
    ):
        raise ValueError("Inconsistent archive")
    for key, entry in source(inputs).items():
        energy = entry["energy"]
        run = entry["run"]
        raw = polarimeter(run) if energy == 54.4 else []
        rows = observation(entry["rows"], raw)
        label = key.split("-")[1]
        if d["measurements"].setdefault(label, rows) != rows:
            raise ValueError(f"Different measurement on {key}")
        y = np.r_[values(run, energy, entry["rows"])[1], [r["prediction"] for r in raw]]
        signed = np.array([sign(r, v) for r, v in zip(rows, y, strict=True)])
        mask = [r["priority"] for r in rows]
        d["bare"][key] = dict(
            predictions=y, signed=signed, primary=summary(signed[mask])
        )
    for name in PROGRAMS:
        v = read(f"{name}-scores.json")
        if v["inputs"] != digest or any(
            sha(root / f) != h for f, h in v["files"].items()
        ):
            raise ValueError("Changed inputs or fits")
        for fold in v["folds"].values():
            for key, stats in fold["direct"].items():
                rows = d["measurements"][key.split("-")[1]]
                signed = [
                    sign(r, y) for r, y in zip(rows, stats["predictions"], strict=True)
                ]
                np.testing.assert_allclose(signed, stats["signed"], rtol=0, atol=1e-10)
        d["searches"][name] = v
    return jsonable(d)


if __name__ == "__main__":
    save(ROOT / "radial.json", generate(ROOT))
