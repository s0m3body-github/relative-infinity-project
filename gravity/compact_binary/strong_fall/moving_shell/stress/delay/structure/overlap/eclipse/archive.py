"""Rebuild the J1539 blue-arm exposure ledger from Keck public metadata."""

import argparse
import csv
import sys
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

QUERY = (
    "select koaid,object,targname,koaimtyp,progid,ra,dec,date_beg,date_end,utc,"
    "mjd_obs,elaptime,ttime,binning,grisname from koa_lris where "
    "((koaid like 'LB.201806%') or (koaid like 'LB.201807%')) and ra between "
    "234.82 and 234.95 and dec between 50.41 and 50.51 order by koaid"
)


def fetch(path):
    params = urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=QUERY))
    with urlopen("https://koa.ipac.caltech.edu/TAP/sync?" + params, timeout=60) as reply:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(reply.read())


def reduce(rows):
    import astropy.units as u
    from astropy.coordinates import EarthLocation, SkyCoord, solar_system_ephemeris
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    site = EarthLocation.from_geodetic(
        -(155 + 28 / 60 + 28.98665 / 3600) * u.deg,
        (19 + 49 / 60 + 33.40757 / 3600) * u.deg,
        13646.92 * 0.3048 * u.m,
    )
    target = SkyCoord("15h39m32.16s", "+50d27m38.8s", frame="icrs")
    starts = [r["date_beg"][:10] + "T" + r["utc"] for r in rows]
    duration = [float(r["elaptime"]) for r in rows]
    middle = Time(starts, format="isot", scale="utc", location=site) + duration * u.s / 2
    with solar_system_ephemeris.set("builtin"):
        barycentric = middle.tdb + middle.light_travel_time(target)
    yield [
        "koaid",
        "programme",
        "object",
        "kind",
        "grism",
        "binning",
        "utc_start",
        "requested_s",
        "seconds",
        "bjd_tdb_mid",
    ]
    for r, start, sec, arrival in zip(rows, starts, duration, barycentric, strict=True):
        yield [
            r["koaid"],
            r["progid"],
            r["object"],
            r["koaimtyp"],
            r["grisname"],
            r["binning"],
            start,
            f"{float(r['ttime']):g}",
            f"{sec:g}",
            f"{arrival.jd:.9f}",
        ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, help="Local KOA query result")
    parser.add_argument("--fetch", action="store_true", help="Download the query to the specified raw path")
    args = parser.parse_args()
    if args.fetch:
        fetch(args.raw)
    with args.raw.open(newline="") as stream:
        csv.writer(sys.stdout, lineterminator="\n").writerows(reduce(list(csv.DictReader(stream))))
