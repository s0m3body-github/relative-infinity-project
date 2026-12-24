"""Fetch accepted jobs by ID, verify the pinned input graph and replay reductions."""

import json
import sys
import importlib
from pathlib import Path
from ..motion.verify import verify

HERE = Path(__file__).parent
BUILD = HERE.parents[2] / "build/double-action"


def main(names):
    specs = json.loads((HERE / "studies.json").read_bytes())
    for name in names or specs:
        mod = importlib.import_module("." + name.removeprefix("action-"), __package__)
        d = verify(
            name,
            True,
            specs=specs,
            source=HERE / "digests.json",
            reducers={name: mod.reduce},
            output=BUILD,
        )
        print(name, d, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
