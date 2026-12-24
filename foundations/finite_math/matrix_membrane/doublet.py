"""Compare a proposed squared-commutator generator to the recorded cavity swap."""

import argparse
import csv
from pathlib import Path

from gravity.quantum_exchange.source_constraints import commutator, product
from simulator.energy_path import dimer_quadratures
from simulator.evidence import swap_revival


def square(a, b):
    """Positive square of the commutator of two self-adjoint inputs."""
    k = commutator(a, b)
    return [[-v for v in row] for row in product(k, k)]


def auxiliary_square():
    a = [[0, 0, 0], [0, 0, 0], [0, 0, 1]]
    b = [[0, 0, 1], [0, 0, 1], [1, 1, 0]]
    return square(a, b)


def compare():
    k = auxiliary_square()
    # The equal diagonal on the observed sector contributes a global phase.
    scalar = swap_revival(lambda hopping, time: (1, 0))
    resolved = swap_revival(
        lambda hopping, time: dimer_quadratures(hopping * k[0][1], time)
    )
    return scalar, resolved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, help="Optional CSV of the 25 paired records per hypothesis."
    )
    out = parser.parse_args().out
    records = []
    for label, report in zip(("two states", "with auxiliary"), compare(), strict=True):
        print(label, report["status"], "RMS", report["comparison"]["hajduch_rmse"])
        records.extend(
            {"hypothesis": label, **p} for p in report["comparison"]["points"]
        )
    if out:
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=records[0])
            writer.writeheader()
            writer.writerows(records)
