"""Propagate the published two-atom uncertainties through the swapped-drive forecast."""

from .analysis import records, switched_drive
from math import sqrt
from statistics import mean


def statistics(data, setting, window):
    r = [r for r in switched_drive(data, window) if r["setting"] == setting]
    e = [p["other_run"] - p["observed"] for p in r]
    rmse = sqrt(mean(x * x for x in e))
    # For one illuminated site of two, phase randomization at the illuminated site
    # gives half of the two-site effective contrast. Endpoints come from the other run.
    plateau = r[0]["source_offset"] + r[0]["active_site_gain"] / 4
    flat = sqrt(mean((p["observed"] - plateau) ** 2 for p in r))
    return (mean(e), rmse, flat, rmse - flat)


def analyse(window):
    data = records("li")
    for setting in data:
        stats = statistics(data, setting, window)
        var = [0.0] * len(stats)
        upper = [0.0] * len(stats)
        for group in data.values():
            for first in group.values():
                shifts = []
                for site, (p, lo, hi) in first.items():
                    # Centered numerical derivative. Times reused in calibration
                    # move together both times they enter the prediction.
                    delta = 1e-5
                    first[site] = (float(p) + delta, lo, hi)
                    plus = statistics(data, setting, window)
                    first[site] = (float(p) - delta, lo, hi)
                    minus = statistics(data, setting, window)
                    first[site] = (p, lo, hi)
                    shifts.append(
                        [
                            (a - b) * float(lo + hi) / (4 * delta)
                            for a, b in zip(plus, minus)
                        ]
                    )
                for i, components in enumerate(zip(*shifts)):
                    var[i] += sum(x * x for x in components)
                    upper[i] += sum(map(abs, components)) ** 2
        print(
            window,
            setting,
            "mean signed, RMS, plateau RMS, difference",
            stats,
            "SE independent sites",
            list(map(sqrt, var)),
            "SE upper across site correlations, independent times",
            list(map(sqrt, upper)),
        )


if __name__ == "__main__":
    for window in ("late", "all"):
        analyse(window)
