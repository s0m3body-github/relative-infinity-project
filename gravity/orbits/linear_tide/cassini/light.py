"""Model the two DSN radio legs using the released spacecraft state at reflection."""

from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation
from astropy.time import Time, TimeDelta
from astropy.utils import iers
from jplephem.spk import SPK

from gravity.orbits.mercury.ranges import C, DAY, epv, masses, norm, station_state
from .records import range_rows, sky_rows, station_echo_delay

J2000 = 2451545
STATIONS = Path(__file__).parents[2] / "mercury/data/stations.txt"


def station_times(rows):
    sites = {}
    for line in STATIONS.read_text().splitlines():
        r = line.split()
        if len(r) == 9 and r[0].rstrip("*").isdigit() and r[1].endswith("m"):
            sites[r[0]] = np.array(r[3:9], float)
    utc = Time([r.utc for r in rows], scale="utc") - TimeDelta(
        [r.delay_us * 1e-6 for r in rows], format="sec"
    )
    coordinates = np.array(
        [
            sites["65*" if r.station == 65 and r.utc < "2005-03" else str(r.station)]
            for r in rows
        ]
    )
    xyz = coordinates[:, :3] + coordinates[:, 3:] * (utc.tt.jyear - 2005)[:, None]
    return Time(
        utc.jd1,
        utc.jd2,
        format="jd",
        scale="utc",
        location=EarthLocation.from_geocentric(*xyz.T, unit=u.m),
    )


def delay(ep, station, target, station_time, bounce, mu):
    length = norm(target - station)
    extra = np.zeros_like(length)
    for body, gm in mu.items():
        p = epv(ep, body, station_time.jd1, station_time.jd2)
        q = epv(ep, body, bounce.jd1, bounce.jd2)
        a, b = station - p, target - q
        # The static logarithm uses the separation of the two body-relative endpoints.
        separation = norm(b - a)
        denom = norm(a) + norm(b) - separation + (2 * gm / C**2 if body == 10 else 0)
        extra += 2 * gm / C**2 * np.log1p(2 * separation / denom)
    return (length + extra) / C


def days(t):
    return (t.jd1 - J2000) + t.jd2


def observe(kernel):
    rows = range_rows()
    receive = station_times(rows)
    t3 = receive.tdb
    r_ref = np.array([r.position for r in rows]).T
    v_ref = np.array([r.velocity for r in rows]).T
    epoch = Time(
        J2000, np.array([r.state_epoch for r in rows]) / DAY, format="jd", scale="tdb"
    )
    with SPK.open(kernel) as ep:
        mu = masses(kernel.stem)
        x3 = station_state(ep, receive)
        down = norm(epv(ep, 6, t3.jd1, t3.jd2) + r_ref - x3) / C
        for _ in range(5):
            bounce = t3 - TimeDelta(down, format="sec")
            target = (
                epv(ep, 6, bounce.jd1, bounce.jd2)
                + r_ref
                + v_ref * (bounce - epoch).sec
            )
            down = delay(ep, x3, target, t3, bounce, mu)
        up = down.copy()
        for _ in range(5):
            tx = Time(
                t3.jd1,
                t3.jd2 - (down + up) / DAY,
                format="jd",
                scale="tdb",
                location=receive.location,
            )
            x1 = station_state(ep, tx)
            up = delay(ep, x1, target, tx, bounce, mu)
        echo = (
            down
            + up
            - (t3.delta_tdb_tt - tx.delta_tdb_tt)
            + np.array([station_echo_delay(r) for r in rows])
        )
        nd = (target - x3) / norm(target - x3)
        nu = (target - x1) / norm(target - x1)
        v2 = epv(ep, 6, bounce.jd1, bounce.jd2, True)[1] / DAY + v_ref
        v1 = epv(ep, 399, tx.jd1, tx.jd2, True)[1] / DAY + tx.location.get_gcrs_posvel(
            tx
        )[1].xyz.to_value(u.km / u.s)
        scale = 2 * (1 - np.sum(nu * v1, axis=0) / C)
        wu = nu / scale
        wd = (
            nd
            * (1 - np.sum(nu * v2, axis=0) / C)
            / (scale * (1 + np.sum(nd * v2, axis=0) / C))
        )
        solar = lambda x, t: x - epv(ep, 10, t.jd1, t.jd2)
        u1, u2, u3 = solar(x1, tx), solar(target, bounce), solar(x3, t3)
        sq = lambda v: np.sum(v * v, axis=0)
        av1 = (sq(u1) + np.sum(u1 * u2, axis=0) + sq(u2)) / 3
        av3 = (sq(u3) + np.sum(u3 * u2, axis=0) + sq(u2)) / 3
        # Metres per 1e-27 s^-2 in the static isotropic constant-curvature metric.
        optical = (
            1000e-27
            * ((up + down) * (sq(u1) + sq(u3)) / 8 - (up * av1 + down * av3) / 8)
            / C
        )
        # VLBA supplies separate coordinate errors. Range records have no individual error column.
        angular = sky_observation(ep)
    return dict(
        observed=np.array([r.echo for r in rows]),
        model=echo,
        tx=days(tx),
        bounce=days(bounce),
        rx=days(t3),
        wd=wd.T,
        wu=wu.T,
        bounce_offset_s=(bounce - epoch).sec,
        optical=optical,
        sky=angular,
    )


def sky_observation(ep):
    rows = sky_rows()
    t3 = Time([r[0] for r in rows], scale="utc").tdb
    earth = epv(ep, 399, t3.jd1, t3.jd2)
    down = np.full(len(rows), 4600.0)
    for _ in range(5):
        t2 = t3 - TimeDelta(down, format="sec")
        target = epv(ep, 6, t2.jd1, t2.jd2)
        down = norm(target - earth) / C
    vector = target - earth
    ra = np.arctan2(vector[1], vector[0]) % (2 * np.pi)
    dec = np.arctan2(vector[2], np.hypot(*vector[:2]))
    eras = np.array([-np.sin(ra), np.cos(ra), 0 * ra]).T
    edec = np.array(
        [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    ).T
    angle = np.array([r[1:3] for r in rows]) * np.pi / 180
    resid = (
        np.column_stack(((angle[:, 0] - ra) * np.cos(dec), angle[:, 1] - dec))
        * 206264806.247
    )
    errors = np.array([r[3:5] for r in rows]) * 1000
    errors[:, 0] *= np.cos(dec)
    gradients = (
        np.stack((eras, edec), axis=1)
        * 206264806.247
        / norm(vector)[:, None, None]
        / 1000
    )
    return dict(tx=days(t2), rx=days(t3), resid=resid, errors=errors, grad=gradients)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kernel", type=Path)
    args = parser.parse_args()
    iers.conf.auto_download = False
    data = observe(args.kernel)
    v = (data["model"] - data["observed"]) * C * 500
    print(
        "range percentiles, metres",
        np.percentile(v, [0, 10, 50, 90, 100]),
        "bounce time errors, s",
        np.percentile(data["bounce_offset_s"], [0, 50, 100]),
    )
    print("sky O-C mas", data["sky"]["resid"])
