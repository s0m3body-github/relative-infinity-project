"""Rebuild the dated Cassini geometry and force sensitivities from an SPK kernel."""

import argparse
import csv
from pathlib import Path
from astropy.utils import iers
from .light import observe
from .response import COLS, observable_response
from .records import range_rows, sky_rows


def export(d, rr, sky, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ("utc", "label", "kind", "nominal", *COLS, "bias", "cable_group")
        )
        for i, r in enumerate(range_rows()):
            writer.writerow(
                (
                    r.utc,
                    f"DSS-{r.station}",
                    "range",
                    d["model"][i],
                    *rr[i],
                    1,
                    int(r.delay_us != 0),
                )
            )
        for i, r in enumerate(sky_rows()):
            for j, label in enumerate(("RA", "Dec")):
                writer.writerow(
                    (r[0], label, "sky", d["sky_resid"][i, j], *sky[i, j], 0, 0)
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel", type=Path, required=True)
    parser.add_argument("--step", type=float, default=2)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    iers.conf.auto_download = False
    data = observe(args.kernel)
    angular = data.pop("sky")
    data.update({"sky_" + k: v for k, v in angular.items()})
    rr, sky = observable_response(args.kernel, data, args.step)
    export(data, rr, sky, args.out)


if __name__ == "__main__":
    main()
