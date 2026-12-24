"""Public Cassini time tags and the pre-2011 calibration split."""

from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE / "data"
SPLIT = "2011-01-01"
SOURCE = "https://ssd.jpl.nasa.gov/dat/planets/cassini_range_avg.txt"


@dataclass(frozen=True)
class Range:
    utc: str
    station: int
    echo: float
    delay_us: float
    state_epoch: float
    position: tuple
    velocity: tuple


def range_rows():
    records = []
    for line in (DATA / "cassini_range_avg.txt").read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        row = line.split()
        records.append(
            Range(
                datetime(*map(int, row[:6])).isoformat(),
                int(row[6]),
                float(row[7]),
                float(row[8]),
                float(row[9]),
                tuple(map(float, row[10:13])),
                tuple(map(float, row[13:16])),
            )
        )
    return records


def sky_rows():
    records = []
    for line in (DATA / "vlbaobs.txt").read_text().splitlines():
        row = line.split()
        if not row or not row[0].isdigit():
            continue
        t = datetime.strptime(" ".join(row[:6]), "%Y %b %d %H %M %S").isoformat()
        ra = 15 * (float(row[6]) + float(row[7]) / 60 + float(row[8]) / 3600)
        dec = abs(float(row[9])) + float(row[10]) / 60 + float(row[11]) / 3600
        records.append(
            (
                t,
                ra,
                -dec if row[9][0] == "-" else dec,
                15 * float(row[12]),
                float(row[13]),
            )
        )
    return records


def station_echo_delay(row):
    """Round-trip seconds between the timing equipment and the station reference."""
    return 2 * row.delay_us * 1e-6


def report():
    from simulator.comparison import Reading, Score, paired_report
    from .fit import load, pair, predict, metrics, mars_coefficient

    data = load()
    late = [d for d in data if d.utc >= SPLIT and d.kind == "range"]
    observed = [
        Reading(f"{d.utc} {d.label} #{i+1}", d.observed) for i, d in enumerate(late)
    ]

    def score(params):
        values = [predict(d, params) for d in late]
        m = metrics(late, values)
        m.update(
            lambda_in_1e_minus_27_s2=params["lambda27"],
            mars_control_sd_1e27=mars_coefficient()[1] if params["lambda27"] else 0.0,
        )
        return Score(values, m["median_abs_m"] <= 30, m)

    h, s = pair(data)
    return paired_report(
        "cassini-echo-tide",
        SOURCE,
        "Held-out median absolute range residual across 84 station/time tags at most 30 m, the published late-era scatter scale.",
        "Pre-2011 DE421 relativistic ephemeris with early Saturn orbit and radio-delay fit, zero extra isotropic tide",
        "m excess over nominal DE421 one-way range",
        observed,
        score(h),
        score(s),
        family="Planetary ephemerides",
    )
