"""Compare sensitivities across paired observations after verification."""

from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[3]
BUILD = ROOT / "build/motion-parity"


def read(name):
    return json.loads((BUILD / f"motion-{name}-result.json").read_bytes())


def radio_summary(data):
    out = {}
    for law in ("alternating", "exp", "harmonic"):
        rows = [x for x in data["paired"] if x["law"] == law]
        (nominal,) = [
            x
            for x in rows
            if (x["case"], x["n"], x["offset"], x["screen"]) == ("primary", 224, 0, 100)
        ]
        out[law] = {}
        for key, z in nominal["scores"].items():
            all_values = [a["scores"][key] for a in rows]
            full = data["nominal"][law][key]
            ref = data["nominal"]["gr"][key]
            omitted = z["omit"]
            out[law][key] = dict(
                n=full["n"],
                new=full["new"],
                settings=len(rows),
                daily=full["day"],
                reference=ref["day"],
                delta=z["day"],
                raw=full["raw"],
                orientation=full["day"] - full["opposite"],
                diagnostics={
                    k: z[k] for k in ("within", "diagonal", "seen", "phase", "raw")
                },
                jc_sm=omitted["JC-SM"],
                baseline_span=[min(omitted.values()), max(omitted.values())],
                baseline_reversals=[e for e, v in omitted.items() if z["day"] * v < 0],
                block_total_span=z["delete_bin_total"],
                paired_span=[
                    min(x["day"] for x in all_values),
                    max(x["day"] for x in all_values),
                ],
                lower_than_reference=sum(x["day"] < 0 for x in all_values),
                orientation_transfers=sum(x["orientation"] < 0 for x in all_values),
            )
    return out


def summary():
    d = read("draw")["summaries"]
    counts = {}
    for k, t in d.items():
        counts[k] = dict(
            n=sum(x["n"] for x in t.values()),
            boundary=sum(x["boundary"] for x in t.values()),
            unresolved=sum(len(x["unresolved"]) for x in t.values()),
            linked=sum(x["counts"].get("optical", 0) for x in t.values()),
            shared=sum(x["counts"].get("shared", 0) for x in t.values()),
        )
    q = read("fit")
    s = read("star")["results"]
    rot = read("spin")["summaries"]
    intervals = {}
    for tilt in (0.9, 1.9, 2.9):
        windows = [
            rot[f"{law}/{tilt}"]["b_for_all"] for law in ("stress", "bare", "unloaded")
        ]
        if not all(windows):
            intervals[tilt] = None
        else:
            lo, hi = max(a for a, b in windows), min(b for a, b in windows)
            intervals[tilt] = [lo, hi] if lo <= hi else None
    rates = [
        s["common/stress"]["named"][k]["scores"]["junction-spectrum"]["synchronous"]
        for k in ("roche", "wide")
    ]
    return dict(
        pulsar=intervals,
        bootstrap=counts,
        optics={
            k: dict(
                delta=x["seven_minus_five"],
                scatter=x["scatter"],
                worst_deletion=min(x["leave_one_out"]),
            )
            for k, x in q["paired"].items()
        },
        star=dict(
            max_change=max(x["max_change"][-1] for x in s.values()),
            max_refinement=max(x["max_feedback_difference"][-1] for x in s.values()),
            changed=sum(len(x["changes"]) for x in s.values()),
            aperture_effect=rates[1] - rates[0],
        ),
        radio=radio_summary(read("radio")),
    )


if __name__ == "__main__":
    (BUILD / "summary.json").write_text(
        json.dumps(summary(), indent=2, allow_nan=False) + "\n"
    )
