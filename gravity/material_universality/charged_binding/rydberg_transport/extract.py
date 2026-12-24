"""Rebuild the daily observations from the original figure vectors and author's tables."""

import argparse
import csv
import hashlib
import io
import re
import tarfile
import zipfile
from datetime import UTC, datetime, time, timedelta
from decimal import Decimal
from pathlib import Path
from zoneinfo import ZoneInfo

from clocks.solar_potential.ephemeris import geometric_ranges


def write(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def check(source, digest):
    if hashlib.sha256(source).hexdigest() != digest:
        raise ValueError("Source edition differs from the documented file")
    return source


def vector_points(paths, ticks, color, width, bottom=0):
    """Use both ends of each error bar. Marker artwork is separately pixel-rounded."""
    y = sorted(
        p["rect"].y0
        for p in paths
        if p["type"] == "s"
        and p["dashes"].startswith("[ ")
        and p["dashes"] != "[] 0"
        and p["rect"].width > 250
        and p["rect"].height < 0.01
        and p["rect"].y0 >= bottom
    )
    if len(y) != len(ticks):
        raise ValueError("Axis ticks differ from the labelled source figure")
    mid_y, mid_v = sum(y) / len(y), sum(ticks) / len(ticks)
    scale = sum((t - mid_v) * (u - mid_y) for u, t in zip(y, ticks, strict=True)) / sum(
        (u - mid_y) ** 2 for u in y
    )
    assert (
        max(abs(mid_v + scale * (v - mid_y) - t) for v, t in zip(y, ticks, strict=True))
        < 0.001
    )
    bars = sorted(
        (
            p["rect"]
            for p in paths
            if p["type"] == "s"
            and len(p["items"]) == 1
            and all(abs(v - c) < 0.01 for v, c in zip(p["color"], color, strict=True))
            and abs(p["width"] - width) < 0.01
            and p["rect"].width < 0.001
            and p["rect"].height > 5
            and p["rect"].y0 >= bottom
        ),
        key=lambda r: r.x0,
    )
    markers = [
        p["rect"]
        for p in paths
        if p["type"] == "f"
        and len(p["items"]) == 8
        and all(t[0] == "c" for t in p["items"])
        and all(abs(v - c) < 0.01 for v, c in zip(p["fill"], color, strict=True))
    ]
    assert len(bars) == 17
    values = []
    for r in bars:
        center = (r.y0 + r.y1) / 2
        assert any(
            abs((m.x0 + m.x1) / 2 - r.x0) < 0.55
            and abs((m.y0 + m.y1) / 2 - center) < 0.55
            for m in markers
        )
        values.append((mid_v + scale * (center - mid_y), abs(scale) * r.height / 2))
    return values


def measurements(raw, out):
    import pymupdf

    black, red = (0, 0, 0), (0.992, 0, 0)
    ticks = [0, -10, -20, -30]
    with tarfile.open(raw / "brandt.tar") as archive:

        def drawing(name, digest):
            source = check(archive.extractfile(name).read(), digest)
            with pymupdf.open(stream=source, filetype="pdf") as doc:
                return doc[0].get_drawings()

        nu = vector_points(
            drawing(
                "Fig_2_Extrapolation_and_Scatter.pdf",
                "2f91ca63daf52f1290590739b522f614434eb8246a480d8335499f0fd12daaad",
            ),
            ticks,
            black,
            1.6,
            320,
        )
        field = vector_points(
            drawing(
                "Fig_3_Efield_mag.pdf",
                "68e37e0917cd28b398f9d27735dea60e9682abd69e52b3a2984bef94de65e985",
            ),
            [0.7, 0.6, 0.5, 0.4, 0.3, 0.2],
            black,
            1.6,
        )
    thesis = check(
        (raw / "brandt-thesis.pdf").read_bytes(),
        "19800e5b8f9a0277d358cd5f475a078041e446f30ce2b5beec3e63d107df0ba8",
    )
    with pymupdf.open(stream=thesis, filetype="pdf") as doc:
        paragraph = doc[140].get_text().split("following")[1].split("Throughout")[0]
        dates = [
            datetime.strptime(s, "%m/%d/%y").date()
            for s in re.findall(r"\d+/\d+/20", paragraph)
        ]
        paths = doc[147].get_drawings()
        cubic = vector_points(paths, ticks, black, 1.024)
        numerical = vector_points(paths, ticks, red, 1.024)
    assert dates == sorted(set(dates)) and len(dates) == 17
    batches = ["A"] * 7 + ["B"] * 2 + ["C"] * 8
    fields = [
        "local_date",
        "batch",
        "frequency_khz",
        "stat_khz",
        "field_v_m",
        "field_se_v_m",
        "thesis_cubic_khz",
        "thesis_cubic_se_khz",
        "thesis_model_khz",
        "thesis_model_se_khz",
    ]
    write(
        out / "brandt.csv",
        fields,
        (
            [d, b, *(f"{v:.6f}" for pair in pairs for v in pair)]
            for d, b, *pairs in zip(
                dates, batches, nu, field, cubic, numerical, strict=True
            )
        ),
    )
    archive = check(
        (raw / "2SnS_DATA.zip").read_bytes(),
        "675661b49327edcdd17c1d3c692872363f0345c9536e22e6db4f7335dee2912a",
    )
    rows = []
    with zipfile.ZipFile(io.BytesIO(archive)) as source:
        for n in (8, 9, 10):
            content = source.read(f"2SnS_DATA/fig4_data_{n}S.csv").decode()
            for i, (pair,) in enumerate(csv.reader(content.splitlines()), 1):
                nu, sigma = pair.strip("{}").split(", ")
                rows.append([n, i, nu, sigma])
    write(
        out / "bullis.csv",
        ["upper_n", "within_series_index", "offset_khz", "stat_khz"],
        rows,
    )
    return dates


def ephemeris(dates, out):
    mountain = ZoneInfo("America/Denver")
    origin = datetime(1858, 11, 17, tzinfo=UTC)
    epochs = []
    for h in (0, 12, 24):
        times = []
        for d in dates:
            local = datetime.combine(d, time(), mountain) + timedelta(hours=h)
            elapsed = local.astimezone(UTC) - origin
            mjd = Decimal(elapsed.days) + Decimal(elapsed.seconds) / 86400
            times.append(str(mjd.quantize(Decimal(".00000001"))))
        epochs.append(geometric_ranges(times))
    write(
        out / "earth_sun.csv",
        ["local_date", "start_au", "noon_au", "end_au"],
        zip(dates, *epochs, strict=True),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--ephemeris", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    dates = measurements(args.source_dir, args.out)
    if args.ephemeris:
        ephemeris(dates, args.out)
