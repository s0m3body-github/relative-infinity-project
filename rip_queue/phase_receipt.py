"""Keep signed detector replays and provenance separate from the full search logs."""

import json

from .data import save, sha
from .replay_g_return import WORK, NODES


def compact(work):
    def read(name):
        return json.loads((work / name).read_bytes())

    def short(report):
        return {
            k: v
            for k, v in report.items()
            if k not in ("predictions", "signed_widths", "raw_polarimeter", "raw")
        }

    transfer = read("transfer.json")
    waves = read("five-energies.json")
    anchors = transfer["anchored"]
    # All targets use the same observations and reference. Remove earlier
    # experimental columns from the measurement table, retaining signed scores.
    rows = {
        e: [
            {
                k: r[k]
                for k in ("angle", "channel", "panel", "data", "bars", "reference")
            }
            for r in table
        ]
        for e, table in waves["measurements"].items()
    }
    for key, table in anchors.pop("measurements").items():
        energy = str(float(key.split("-")[-1]))
        for row, original in zip(rows[energy], table, strict=True):
            if any(row[k] != original[k] for k in row):
                raise ValueError(f"Different measurement in {key}")
    (ratio_index,) = (
        i
        for i, row in enumerate(rows["54.4"])
        if row["angle"] == 140 and row["channel"] == "s_over_p"
    )
    for i, fit in enumerate(anchors["eligible"]):
        for name, result in fit["scores"].items():
            if i or not name.startswith(("34-", "36-")):
                fit["scores"][name] = short(result)
                if name.endswith("-54.4"):
                    fit["scores"][name]["ratio_140"] = result["predictions"][
                        ratio_index
                    ]
    for panel in ("phases", "low"):
        transfer[panel]["all"]["direct"] = {
            k: short(v) for k, v in transfer[panel]["all"]["direct"].items()
        }
    transfer["phases"]["frozen"] = {
        k: short(v) for k, v in transfer["phases"]["frozen"].items()
    }
    for modes in waves["native"].values():
        for scores in modes.values():
            for name in scores:
                if name != "native":
                    scores[name] = short(scores[name])
    for models in waves["phases"].values():
        for fit in models.values():
            del fit["finalists"]
    receipts = waves["checks"].pop("receipts")
    return dict(
        wave_source="99cf797289a559ebd13b85d9042f520bd9a911e8",
        wave_archive_sha256=sha(work / "source.tgz"),
        dispatch_sha256=sha(work / "dispatch.py"),
        wave_inputs={
            node: {k: v["sha256"] for k, v in receipts.items() if v["host"] == node}
            for node in NODES
        },
        measurements=rows,
        checks=waves["checks"],
        native=waves["native"],
        phase_grid=waves["phases"],
        disk=waves["envelopes"],
        new_beams=read("extended-beams.json"),
        **transfer,
    )


if __name__ == "__main__":
    save(WORK / "phase-tests.json", compact(WORK))
