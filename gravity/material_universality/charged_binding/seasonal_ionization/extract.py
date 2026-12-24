"""Rebuild the Zürich scan offsets from the vector figure and obtain MIT's geometric ranges."""

import argparse
import csv
import tarfile
from datetime import UTC, date, datetime, time, timedelta
from decimal import Decimal
from pathlib import Path
from zoneinfo import ZoneInfo

from clocks.solar_potential.ephemeris import geometric_ranges
from ..rydberg_transport.extract import check, write

DATA = Path(__file__).with_name("data")
THESIS_SHA256 = "f153cfa8fd9c0f7e87e2daf886bccfc177519829b6cf51f83d58cdf6886a65a1"


def scan_vectors(source, out):
    import pymupdf

    with pymupdf.open(
        stream=check(source.read_bytes(), THESIS_SHA256), filetype="pdf"
    ) as doc:
        drawing = doc[128].get_drawings()
    xticks = [p["rect"].x0 for p in drawing[5:11]]
    bottom, zero, top = [p["rect"].y0 for p in drawing[11:14]]
    scale = 400 / (bottom - top)
    assert abs((bottom + top) / 2 - zero) * scale < 0.001
    colors = {(31, 119, 180): (20, 0), (255, 127, 14): (20, 1), (44, 160, 44): (24, 1)}
    scans = []
    for i, (bar, marker) in enumerate(
        zip(drawing[14:539], drawing[542:1067], strict=True)
    ):
        r, m = bar["rect"], marker["rect"]
        x = (r.x0 - xticks[0]) * 500 / (xticks[-1] - xticks[0])
        center = (r.y0 + r.y1) / 2
        assert r.width == 0 and abs(x - i) < 0.001
        assert (
            abs((m.x0 + m.x1) / 2 - r.x0) < 0.002
        )  # PDF points, one scan spacing is 0.30 pt
        assert abs((m.y0 + m.y1) / 2 - center) * scale < 0.001
        assert marker["fill"] == bar["color"]
        n, f = colors[tuple(round(c * 255) for c in bar["color"])]
        scans.append((i, n, f, f"{(zero-center)*scale:.3f}", f"{r.height*scale/2:.3f}"))
    write(
        out / "zurich_scans.csv",
        ["plot_index", "upper_n", "initial_f", "offset_khz", "bar_khz"],
        scans,
    )


def ephemeris(out):
    with (DATA / "mit_circular.csv").open(newline="") as stream:
        dates = sorted(
            {date.fromisoformat(r["local_date"]) for r in csv.DictReader(stream)}
        )
    eastern = ZoneInfo("America/New_York")
    origin = datetime(1858, 11, 17, tzinfo=UTC)
    times = []
    for d in dates:
        for h in (0, 12, 24):
            instant = datetime.combine(d, time(), eastern) + timedelta(hours=h)
            elapsed = instant.astimezone(UTC) - origin
            mjd = Decimal(elapsed.days) + Decimal(elapsed.seconds) / 86400
            times.append(str(mjd.quantize(Decimal(".00000001"))))
    ranges = geometric_ranges(times)
    write(
        out / "earth_sun.csv",
        ["local_date", "start_au", "noon_au", "end_au"],
        [(d, *ranges[3 * i : 3 * i + 3]) for i, d in enumerate(dates)],
    )


def stark_spectra(source, out):
    import pymupdf

    with tarfile.open(source) as archive:
        pdf = check(
            archive.extractfile("Fig9.pdf").read(),
            "5bbb4fde84e9a5248893a948ab4bb63727e268464b89d4262c0c305547196f13",
        )
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        paths = doc[0].get_drawings()
    zero = paths[5]["rect"].x0
    mhz_per_pt = 200 / (paths[7]["rect"].x0 - paths[3]["rect"].x0)
    intensity_per_pt = 0.4 / (paths[9]["rect"].y0 - paths[10]["rect"].y0)
    intervals = [(14, 186), (187, 377), (378, 584), (585, 805)]
    samples = []
    for i, (start, end) in enumerate(intervals):
        baseline = paths[9 + i]["rect"].y0
        curve = paths[start - 1]
        assert curve["type"] == "s" and len(curve["items"]) > 90
        for marker in paths[start:end]:
            assert (
                marker["type"] == "fs"
                and len(marker["items"]) == 8
                and marker["fill"] == (0, 0, 0)
            )
            r = marker["rect"]
            x = ((r.x0 + r.x1) / 2 - zero) * mhz_per_pt
            loss = ((r.y0 + r.y1) / 2 - baseline) * intensity_per_pt
            samples.append((f"{.4*(i+1):.1f}", f"{x:.5f}", f"{loss:.6f}"))
    write(
        out / "stark_spectra.csv",
        ["nominal_v_cm", "relative_mhz", "absorption_plot_units"],
        samples,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--thesis", type=Path)
    p.add_argument("--stark-source", type=Path)
    p.add_argument("--ephemeris", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.thesis:
        scan_vectors(args.thesis, args.out)
    if args.stark_source:
        stark_spectra(args.stark_source, args.out)
    if args.ephemeris:
        ephemeris(args.out)
