"""Recover paired block overlaps for uncertainty propagation from the existing Fig. 3c reduction."""

import csv
from pathlib import Path

import numpy as np

from quantum.energy_exchange.tomography.analyse import HERE, maps_and_basis


def main():
    with (
        np.load(HERE / "data/fig3c_counts.npz") as data,
        Path(__file__).with_name("tomography_blocks.csv").open("w", newline="") as f,
    ):
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["method", "block", "one_photon", "two_photon"])
        for method in ["Wigner", "characteristic"]:
            obs, basis, cal = maps_and_basis(data, method, cutoff=2)
            weights = (0.1 / cal[:, 2]) ** 2 / np.pi
            overlaps = (obs * basis).sum(axis=(1, 2)) * weights[:, None]
            for i, (_, one, two) in enumerate(overlaps, 1):
                writer.writerow([method, i, one, two])


if __name__ == "__main__":
    main()
