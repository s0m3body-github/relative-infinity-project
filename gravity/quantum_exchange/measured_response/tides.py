"""Glasgow processed gravity and a second calculation of the accelerating field."""

import argparse
import csv
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from .extract import verify, write


HERE = Path(__file__).resolve().parent
CUTOFF = datetime(2019, 4, 14)


def reduce_workbook(source, output):
    from openpyxl import load_workbook

    verify(source, "613ba361618cedd8dabb1ff1b8b2ebdd2b312ce930f4dd96f0bbd72306ec6eca")
    sheet = load_workbook(source, read_only=True, data_only=True).active
    rows = sheet.values
    metadata = [next(rows) for _ in range(6)]
    assert metadata[1][1] == 55.87189 and metadata[2][1] == -4.29162
    assert metadata[-1][:3] == ("Time", "MEMS (ugal)", "Synthetic Tides (ugal)")
    hours = {}
    previous = None
    for t, sensor, synthetic in rows:
        assert previous is None or t > previous
        previous = t
        h = t.replace(minute=0, second=0, microsecond=0)
        b = hours.setdefault(h, [0, 0.0, 0.0])
        b[0] += 1
        b[1] += sensor
        b[2] += synthetic
    write(
        output,
        ["archive_hour", "samples", "measured_uGal", "synthetic_uGal"],
        (
            (h.isoformat(), n, f"{s/n:.8f}", f"{m/n:.8f}")
            for h, (n, s, m) in hours.items()
        ),
    )


def rigid_gravity(hours, utc_offset):
    import erfa

    # Six midpoint samples per clock hour. All positions are in metres.
    unix_epoch = datetime(1970, 1, 1)
    t = np.array([(h - unix_epoch).total_seconds() for h in hours])[:, None]
    utc_days = ((t - 3600 * utc_offset + np.arange(300, 3600, 600)) / 86400).ravel()
    tt_days = utc_days + 69.184 / 86400
    origin = 2440587.5
    rotation = erfa.c2t06a(origin, tt_days, origin, utc_days, 0.0, 0.0)
    sun = -erfa.epv00(origin, tt_days)[0]["p"]
    moon = erfa.moon98(origin, tt_days)["p"]
    lon, lat = np.radians([-4.29162, 55.87189])
    site = erfa.gd2gc(1, lon, lat, 23.5)
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    result = np.zeros(len(utc_days))
    for gm, xyz in [(1.32712440018e20, sun), (4.9028001e12, moon)]:
        center = np.einsum("nij,nj->ni", rotation, xyz) * 149597870700
        local = center - site
        differential = (
            local / np.linalg.norm(local, axis=1)[:, None] ** 3
            - center / np.linalg.norm(center, axis=1)[:, None] ** 3
        )
        result -= gm * (differential @ up) * 1e8  # positive downward, microGal
    return result.reshape(-1, 6).mean(axis=1)


def analyse(path, output=None):
    with path.open() as stream:
        all_rows = list(csv.DictReader(stream))
    rows = [r for r in all_rows if int(r["samples"]) >= 600]
    hours = [datetime.fromisoformat(r["archive_hour"]) for r in rows]
    training = np.array([h < CUTOFF for h in hours])
    test = ~training
    sensor = np.array([float(r["measured_uGal"]) for r in rows])
    synthetic = np.array([float(r["synthetic_uGal"]) for r in rows])

    def corr(x, y):
        return np.corrcoef(x, y)[0, 1]

    print(
        f"Archive: {sum(int(r['samples']) for r in all_rows)} samples, {len(all_rows)} occupied hours, {len(rows)} full; {sum(training)} train, {sum(test)} test"
    )
    candidates = [rigid_gravity(hours, offset) for offset in (0, 1)]
    ranks = [corr(x[training], synthetic[training]) for x in candidates]
    choice = int(np.argmax(ranks))
    print(
        "Calibration synthetic vs rigid correlations for UTC and British summer time:",
        ranks,
        "selected offset",
        choice,
    )
    rigid = candidates[choice]
    print("Full hourly archive sensor / synthetic correlation", corr(sensor, synthetic))
    predicted = {}
    for label, x in [
        ("rigid", rigid),
        ("archive_synthetic", synthetic),
        ("constant", np.zeros_like(sensor)),
    ]:
        design = np.column_stack((np.ones(len(x)), x))
        origin, gain = np.linalg.lstsq(design[training], sensor[training], rcond=None)[
            0
        ]
        forecast = origin + gain * x
        predicted[label] = forecast
        error = forecast[test] - sensor[test]
        correlation = corr(x[test], sensor[test]) if np.ptp(x[test]) else float("nan")
        print(
            f"{label}: offset {origin:.3f}, gain {gain:.4f}, later R {correlation:.4f}, RMS {np.mean(error**2)**0.5:.3f} uGal, mean error {np.mean(error):+.3f} uGal"
        )
    # Positive sign means measured waveform follows a delayed template.
    for start in (0, 1):
        take = training if start == 0 else test
        target = {h: y for h, y, ok in zip(hours, synthetic, take) if ok}
        lags = range(-3, 4)
        common = [
            i
            for i, h in enumerate(hours)
            if take[i] and all(h - timedelta(hours=l) in target for l in lags)
        ]
        correlations = [
            corr(
                sensor[common], [target[hours[i] - timedelta(hours=l)] for i in common]
            )
            for l in lags
        ]
        print(
            "Sensor / archived template lag scan",
            ("early", "late")[start],
            list(zip(lags, np.round(correlations, 3))),
        )
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        write(
            output,
            [
                "archive_hour",
                "part",
                "sensor",
                "synthetic",
                "rigid",
                "rigid_prediction",
                "rigid_minus_sensor",
                "template_prediction",
                "template_minus_sensor",
            ],
            (
                (
                    h.isoformat(),
                    "early" if training[i] else "later",
                    sensor[i],
                    synthetic[i],
                    rigid[i],
                    predicted["rigid"][i],
                    predicted["rigid"][i] - sensor[i],
                    predicted["archive_synthetic"][i],
                    predicted["archive_synthetic"][i] - sensor[i],
                )
                for i, h in enumerate(hours)
            ),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path)
    parser.add_argument("--hourly", type=Path, default=HERE / "glasgow_hourly.csv")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.workbook:
        reduce_workbook(args.workbook, args.hourly)
    else:
        analyse(args.hourly, args.output)
