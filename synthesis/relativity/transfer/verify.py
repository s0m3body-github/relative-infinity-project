"""Reuse the frozen attempt, evidence and grid checks for the transfer studies."""

import argparse
import json
from pathlib import Path
from ..motion.verify import verify
from . import arrival, modes, pattern, sky, torsion, variability

HERE = Path(__file__).parent
BUILD = HERE.parents[2] / "build/causal-parity"
SPECS = json.loads((HERE / "studies.json").read_bytes())
SOURCE = HERE / "digests.json"
REDUCERS = {
    "transfer-" + m.__name__.rsplit(".", 1)[-1]: m.reduce
    for m in (arrival, modes, pattern, sky, torsion, variability)
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()
    for name in args.names or SPECS:
        print(
            name,
            verify(
                name,
                args.fetch,
                specs=SPECS,
                source=SOURCE,
                reducers=REDUCERS,
                output=BUILD,
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
