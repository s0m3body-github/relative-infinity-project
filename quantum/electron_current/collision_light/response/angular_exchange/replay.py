"""Verify all 205 preceding reports, the measured additions and both preparations."""

import argparse
import hashlib
import json
from pathlib import Path
from ..channel_transfer import replay
from .heldout import HERE


def verify(folder):
    base = HERE.parent
    inputs = [
        *sorted((HERE / "data").glob("*")),
        *sorted(HERE.glob("*protocol.txt")),
        base / "mixture_pixels.csv",
        base / "data/target34.json",
        base / "data/target36.json",
        base / "channel_transfer/orbitals.csv",
    ]
    result = replay.verify(folder, base / "channel_transfer/replay.json", inputs)
    result["corrected_photon_table_sha256"] = hashlib.sha256(
        (base.parent / "data/correlations_2006.csv").read_bytes()
    ).hexdigest()
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.write_text(
        json.dumps(verify(args.folder), indent=2, ensure_ascii=False, allow_nan=False)
        + "\n"
    )
