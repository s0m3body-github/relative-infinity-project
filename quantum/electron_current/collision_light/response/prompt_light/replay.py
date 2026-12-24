"""Verify every preceding report, the input tables, and both prepared suites."""

import json
from argparse import ArgumentParser
from pathlib import Path
from .detector import HERE, DATA
from ..channel_transfer import replay
from ..material_channels import model
from ..orbital_mixing.contact import DATA as MIXING_DATA
from ..angular_exchange.heldout import HERE as ANGULAR

if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    inputs = [
        *sorted(DATA.iterdir()),
        *sorted(HERE.glob("*protocol.txt")),
        MIXING_DATA / "fit34.json",
        MIXING_DATA / "fit36.json",
        MIXING_DATA / "ccc-ground.csv",
        model.DATA / "williams1981_ratios.csv",
        ANGULAR / "data/williams1981_counts.csv",
    ]
    for n in (34, 36):
        inputs.extend(
            (
                model.DATA / f"open{n}.json.gz",
                MIXING_DATA / f"open{n}-55.json.gz",
                MIXING_DATA / f"dipole{n}.json",
            )
        )
    r = replay.verify(p.parse_args().folder, MIXING_DATA.parent / "replay.json", inputs)
    (HERE / "replay.json").write_text(
        json.dumps(r, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
