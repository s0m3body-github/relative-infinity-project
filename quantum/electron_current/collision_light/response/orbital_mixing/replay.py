"""Verify the frozen pre-existing reports, the new references and both preparations."""

import argparse
import json
from pathlib import Path
from ..material_channels import model
from ..channel_transfer import replay
from .contact import DATA, HERE


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    folder = p.parse_args().folder
    inputs = [
        *sorted(DATA.iterdir()),
        *sorted(HERE.glob("*protocol.txt")),
        model.HERE.parent / "mixture_pixels.csv",
        model.DATA / "williams1981_ratios.csv",
        model.DATA / "williams2006_totals.csv",
        model.DATA / "open34.json.gz",
        model.DATA / "open36.json.gz",
    ]
    verified = replay.verify(folder, model.HERE / "replay.json", inputs)
    (HERE / "replay.json").write_text(
        json.dumps(verified, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
