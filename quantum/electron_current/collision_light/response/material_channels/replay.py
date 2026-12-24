"""Verify the frozen measurement reports, and summarize the material controls across both bases."""

import argparse
import json
from pathlib import Path
from ..channel_transfer import replay as previous
from .model import DATA, HERE


def summarize(folder):
    result = {}
    for n in (34, 36):
        study = json.loads((folder / f"study{n}.json").read_bytes())
        out = {}
        for name, r in study["trials"].items():
            f = r["mixture50"]
            counts = r["williams1981"]["summed"]
            out[name] = dict(
                strength=r["g"],
                within50=sum(abs(q["finite_bars"]) <= 2 for q in f),
                count50_at67=next(q for q in f if q["angle"] == 67),
                count54_at100=next(q for q in counts if q["angle"] == 100),
                original_widths={
                    label: sum(abs(p["finite_printed_widths"]) <= 1 for p in rows)
                    for label, rows in r["williams1981"].items()
                },
                n3_angles=r["n3_angles"]["metrics"],
                n3_totals=r["n3_totals"]["metrics"],
                common_scale=r["n3_common_scale"],
                quadrature_change=r["n3_max_quadrature_difference"],
                controls=r["controls"],
            )
        result[n] = dict(collision_checks=study["collision_checks"], trials=out)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    (HERE / "results.json").write_text(
        json.dumps(summarize(args.folder), indent=2, allow_nan=False) + "\n"
    )
    inputs = (
        sorted(DATA.glob("*"))
        + sorted(HERE.glob("*protocol.txt"))
        + [HERE.parent / "mixture_pixels.csv"]
    )
    replay = previous.verify(
        args.folder, HERE.parent / "angular_exchange/replay.json", inputs
    )
    (HERE / "replay.json").write_text(
        json.dumps(replay, indent=2, allow_nan=False, ensure_ascii=False) + "\n"
    )
