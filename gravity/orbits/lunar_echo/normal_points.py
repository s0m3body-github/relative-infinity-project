"""APOLLO transmit epochs, two-way measurements and same-night reflector comparisons."""

import hashlib
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timedelta
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).parent
SPLIT = "2019-01-01"
TARGETS = ["Apollo 11", "Lunokhod 1", "Apollo 14", "Apollo 15", "Lunokhod 2"]
C = 299792458
M_PER_PS = C * 0.5e-12


@dataclass(frozen=True)
class Point:
    utc: str
    target: int
    time_s: Fraction
    error_ps: Fraction | None
    pressure_hpa: float
    temperature_c: float
    humidity_pct: float


def read():
    data = (HERE / "data/APOLLO_2006_2020.np").read_bytes()
    if (
        hashlib.sha256(data).hexdigest()
        != "adbb3e0dde9a7fe6c6b65bdc514bd6fb050ce47843e4df9e9ee2080189b4b46c"
    ):
        raise ValueError("Expected the corrected 2023 APOLLO release")
    result = []
    for line in data.decode("ascii").splitlines():
        assert line[:2] == "51" and line[38:43] == "70610" and int(line[68:73]) == 5320
        y, m, d, h, minute = (
            int(line[i:j]) for i, j in [(2, 6), (6, 8), (8, 10), (10, 12), (12, 14)]
        )
        s, frac = divmod(int(line[14:23]), 10**7)
        utc = f"{y:04d}-{m:02d}-{d:02d}T{h:02d}:{minute:02d}:{s:02d}.{frac:07d}"
        result.append(
            Point(
                utc,
                int(line[37]),
                Fraction(int(line[23:37]), 10**13),
                Fraction(int(line[46:52]), 10),
                int(line[56:62]) / 100,
                int(line[62:66]) / 10,
                int(line[66:68]),
            )
        )
    return result


def systematic_ps(utc):
    epoch = utc[:19]
    if epoch in ("2012-04-06T06:29:35", "2012-04-06T06:36:50"):
        return 23
    if epoch == "2012-04-07T07:44:05":
        return 60
    if epoch[:10] <= "2010-10-30":
        return 17
    if epoch[:10] <= "2012-04-06":
        return 60
    if epoch[:10] <= "2013-09-01":
        return 23
    return 0


def split_relative(barycenter, relative, earth_gm, moon_gm):
    total = earth_gm + moon_gm
    return (
        barycenter - moon_gm / total * relative,
        barycenter + earth_gm / total * relative,
    )


def brackets(points):
    """Indices and weights for the same-night Apollo 15 interpolation."""
    nights = defaultdict(list)
    for i, row in enumerate(points):
        t = datetime.fromisoformat(row.utc[:26])
        nights[t.date()].append((t, i))
    for group in nights.values():
        anchors = sorted((t, i) for t, i in group if points[i].target == 3)
        times = [t for t, _ in anchors]
        for t, i in group:
            j = bisect_left(times, t)
            if points[i].target == 3 or j == 0 or j == len(anchors):
                continue
            t0, a = anchors[j - 1]
            t1, b = anchors[j]
            yield i, a, b, (t - t0) / (t1 - t0)


def bracketed(points, residual):
    """Other reflector minus an Apollo 15 interpolation, with both anchors that night."""
    if len(points) != len(residual):
        raise ValueError("Each station measurement needs one residual")
    return [
        (points[i], residual[i] - ((1 - w) * residual[a] + w * residual[b]))
        for i, a, b, w in brackets(points)
    ]


def verify_crd(path):
    """Match the authors’ two published reductions at their quoted 0.1 ps precision."""
    content = path.read_bytes()
    if hashlib.md5(content).hexdigest() != "d1e5d8dc2afd1c5c61884883cd0a0ef6":
        raise ValueError(
            "Expected the CRD companion to the corrected 2023 APOLLO release"
        )
    points = {(p.utc, p.target): p for p in read()}
    reflectors = ("apollo11", "luna17", "apollo14", "apollo15", "luna21")
    changes = []
    errors = []
    for line in content.decode("ascii").splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "h3":
            reflector = reflectors.index(p[1].lower())
        elif p[0] == "h4":
            start = datetime(*map(int, p[2:8]))
        elif p[0] == "11":
            seconds = Fraction(p[1])
            t = start.replace(hour=0, minute=0, second=0) + timedelta(
                seconds=int(seconds)
            )
            if t < start:
                t += timedelta(days=1)
            frac = (seconds - int(seconds)) * 10**7
            if frac.denominator != 1:
                raise ValueError(
                    "Epoch has higher precision than the fixed-width record"
                )
            row = points.pop((f"{t.isoformat()}.{int(frac):07d}", reflector))
            changes.append(abs(Fraction(p[2]) - row.time_s) * 10**12)
            errors.append(abs(Fraction(p[7]) - row.error_ps))
    if points or max(changes) > Fraction(1, 10) or max(errors) > Fraction(1, 10):
        raise ValueError(
            "The two normal point releases disagree beyond last-digit rounding"
        )
    return len(changes), max(changes), max(errors)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=verify_crd.__doc__)
    parser.add_argument("crd", type=Path)
    n, dt, de = verify_crd(parser.parse_args().crd)
    print(
        f"{n} matched records; maximum time and error differences {float(dt):g}, {float(de):g} ps"
    )
