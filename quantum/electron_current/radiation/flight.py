"""Transfer from the falling transition using its derived five-column charge current."""

import argparse
import csv
from pathlib import Path

from gravity.spherical_collapse.material_mirror.falling import moving_pulse

from .current import orbital


def late_count(n, source_contrast, detector_contrast, layout="bulk", step=0.125):
    source = orbital(4, str(source_contrast))
    detector = orbital(4, str(detector_contrast))
    row = moving_pulse(
        n,
        197000,
        "orbital",
        "orbital",
        layout,
        proper_frequency=4000.0,
        gate_fraction=n / 128,
        source_profile=source,
        receiver_profile=detector,
        sample_step=step,
    )
    return {
        **row,
        "source_contrast": source_contrast,
        "detector_contrast": detector_contrast,
    }


def reproduce(out):
    with out.open("w", newline="") as fp:
        table = None
        for n in (16, 32):
            for layout in ("bulk", "terminal"):
                for src in (0, 0.8):
                    for det in (0, 0.8):
                        row = late_count(n, src, det, layout)
                        if abs(row["norm_balance"] - 1) > 5e-5:
                            raise ArithmeticError(
                                "The emission and all readout channels must balance."
                            )
                        if table is None:
                            table = csv.DictWriter(fp, fieldnames=row)
                            table.writeheader()
                        table.writerow(row)
                        fp.flush()
        for contrast in (0, 0.8):
            table.writerow(late_count(16, contrast, contrast, step=0.01))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    reproduce(p.parse_args().out)
