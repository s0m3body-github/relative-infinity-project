"""Compare two externally fixed expansion rates with the five H0DN flow masers."""

import json
from math import hypot, log, log10, sqrt
from pathlib import Path

TABLE = Path(__file__).with_name("megamaser.dat")
VELOCITY_COLUMNS = {"2M++": 7, "group": 6, "CF3": 8, "M2000": 9}
# H0DN V15 omits these five distances. The microwave value is from the final paper.
RATES = {"local_without_flow_masers": (73.6331, 0.8409), "flat_lcdm_cmb": (67.19, 0.38)}


def compare(rows, velocity_column):
    q0, j0 = -0.55, 1
    records = []
    for row in rows:
        distance = float(row[1])
        distance_error = (abs(float(row[2])) + abs(float(row[3]))) / 2
        velocity = float(row[velocity_column])
        z = velocity / 299792.458
        # H0DN low-redshift angular-diameter distance times H0, in km/s.
        rate_times_distance = velocity * (
            1 - (q0 + 3) * z / 2 + (11 + 7 * q0 + 3 * q0**2 - j0) * z**2 / 6
        )
        log_rate = log10(rate_times_distance / distance)
        velocity_error = hypot(float(row[5]), 240)
        sigma = hypot(distance_error / distance, velocity_error / velocity) / log(10)
        records.append((row[0], log_rate, sigma))
    weight = sum(1 / sigma**2 for _, _, sigma in records)
    mean = sum(value / sigma**2 for _, value, sigma in records) / weight
    internal = sum(((value - mean) / sigma) ** 2 for _, value, sigma in records)
    predictions = {}
    for name, (rate, error) in RATES.items():
        expected = log10(rate)
        # All five predictions share one calibration. It affects only their mean.
        mean_variance = 1 / weight + (error / (rate * log(10))) ** 2
        predictions[name] = {
            "chi_squared": internal + (expected - mean) ** 2 / mean_variance,
            "predicted_minus_observed_log10_rate": {
                galaxy: expected - value for galaxy, value, _ in records
            },
        }
    return {
        "galaxies": len(records),
        "maser_rate_km_s_Mpc": 10**mean,
        "maser_rate_error_km_s_Mpc": log(10) * 10**mean / sqrt(weight),
        "fixed_rates": predictions,
    }


def report():
    rows = []
    for line in TABLE.read_text().splitlines():
        fields = line.partition("#")[0].split()
        if fields:
            rows.append(fields)
    return {name: compare(rows, column) for name, column in VELOCITY_COLUMNS.items()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
