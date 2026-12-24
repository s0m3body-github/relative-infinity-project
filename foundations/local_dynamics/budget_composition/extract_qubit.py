"""Extract the authors' 39 experimental overlap means and plotted spreads."""

import argparse
from hashlib import file_digest
from pathlib import Path
import h5py

from foundations.local_dynamics.phase_carrier.study import save


def extract(path, out):
    with path.open("rb") as stream:
        if (
            file_digest(stream, "sha256").hexdigest()
            != "8ef267f265bf5b46cc9e7f37c3c2465762dea2e1dd0642e1f44fea25c4c00c04"
        ):
            raise ValueError("Expected data/fig1.h5 from the v3 archive")
    rows = []
    with h5py.File(path) as f:
        for omega in ("-2.5", "0", "2.5"):
            g = f["Omega=" + omega]
            for t, obs, spread in zip(
                g["ts_exp"], g["overlaps_exp_mean"], g["overlaps_exp_std"], strict=True
            ):
                rows.append(
                    dict(
                        drive_MHz=omega,
                        ns=float(t),
                        overlap=float(obs),
                        spread=float(spread),
                    )
                )
    out.mkdir(parents=True, exist_ok=True)
    save(out / "qubit_overlaps.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fig1", type=Path)
    parser.add_argument("--out", type=Path, default=Path("build/budget-composition"))
    args = parser.parse_args()
    extract(args.fig1, args.out)
