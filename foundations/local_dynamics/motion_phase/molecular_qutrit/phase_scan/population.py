"""Use the two remaining off-arc phases as extra controls, reserving the entire central arc."""

import argparse
from math import pi
from pathlib import Path
from statistics import mean, variance
import numpy as np
from .scans import count_scans, counts, write


def run():
    old = {(r["scan"], r["phase_pi"]): r for r in counts()}
    out = []
    x = np.array([-1.0, -0.75, -0.5, 0.5, 0.75])

    def design(phi):
        return np.column_stack((np.ones(len(phi)), np.cos(pi * phi), np.sin(pi * phi)))

    targets = np.array([-0.25, 0.0, 0.25])
    hat = design(targets) @ np.linalg.pinv(design(x))
    for scan, data in count_scans():
        samples = [data[-1.0] + data[1.0], *(data[v] for v in x[1:])]
        predictions = hat @ np.array(list(map(mean, samples)))
        for phase, v, w in zip(targets, predictions, hat):
            r = old[scan, phase]
            propagated = sum(
                a * a * variance(group) / len(group) for a, group in zip(w, samples)
            )
            out.append(
                dict(
                    scan=scan,
                    phase_pi=phase,
                    observed=r["observed"],
                    observed_se=r["observed_se"],
                    three_controls=r["prediction"],
                    five_controls=v,
                    five_minus_observed=v - r["observed"],
                    residual_se=(propagated + r["observed_se"] ** 2) ** 0.5,
                    constant=mean(mean(s) for s in samples),
                )
            )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    write(arg.out, run())
