"""Reconstruct the DSN round-trip clock record at each published UTC reception."""

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation
from astropy.time import Time, TimeDelta
from astropy.utils import iers
from jplephem.spk import SPK


HERE = Path(__file__).resolve().parent
DAY = 86400
C = 299792.458  # km/s
GM = {10: 132712440041.279419, 1: 22031.868551, 2: 324858.592,
      399: 398600.435507, 301: 4902.800118, 4: 42828.375816,
      5: 126712764.1, 6: 37940584.8418, 7: 5794556.4, 8: 6836527.1, 9: 975.5}


def header_constants(name):
    header = (HERE / "data" / ("header."+name.removeprefix("de"))).read_text()
    names = header.split("GROUP   1040")[1].split("GROUP   1041")[0].split()[1:]
    values = header.split("GROUP   1041")[1].split("GROUP   1050")[0].split()[1:]
    # The 572-constant edition pads its last row of three values with a zero.
    return dict(zip(names, (float(s.replace("D", "E")) for s in values[:len(names)]), strict=True))


def masses(name):
    if name == "de440s":
        return GM
    fields = header_constants(name)
    factor = fields["AU"]**3 / DAY**2
    mu = {i: fields["GM"+str(i)]*factor for i in (1, 2, 4, 5, 6, 7, 8, 9)}
    mu[10] = fields["GMS"]*factor
    mu[301] = fields["GMB"]*factor / (1+fields["EMRAT"])
    mu[399] = mu[301]*fields["EMRAT"]
    return mu


@dataclass
class Data:
    labels: list
    transmit: list
    receive: list
    time: Time
    tx_site: EarthLocation
    observed: np.ndarray


def load():
    stations = {}
    for line in (HERE / "data/stations.txt").read_text().splitlines():
        row = line.split()
        if len(row) == 9 and row[0].isdigit() and row[1].endswith("m"):
            stations[int(row[0])] = np.array(row[3:9], float)
    labels, tx, rx, cable, measured = [], [], [], [], []
    for line in (HERE / "data/messenger.txt").read_text().splitlines():
        row = line.split()
        if not row or row[0] != "11":
            continue
        tx.append(int(row[1]))
        rx.append(int(row[2]))
        labels.append(datetime.strptime(" ".join(row[3:7]), "%Y %b %d %H:%M:%S").isoformat())
        measured.append(float(row[7]) * 1e-6)
        cable.append(float(row[8]))
        assert cable[-1] == (77 if rx[-1] in (24, 25, 26) else 0)
    utc = Time(labels, format="isot", scale="utc") - TimeDelta(np.array(cable)*1e-6, format="sec")
    def sites(ids):
        state = np.array([stations[i] for i in ids])
        xyz = state[:, :3] + state[:, 3:] * (utc.tt.jyear - 2005)[:, None]
        return EarthLocation.from_geocentric(*xyz.T, unit=u.m)
    reception = Time(utc.jd1, utc.jd2, format="jd", scale="utc", location=sites(rx))
    return Data(labels, tx, rx, reception, sites(tx), np.array(measured))


def epv(ep, body, jd1, jd2, velocity=False):
    pair = (3, body) if body in (399, 301) else (0, body)
    seg = ep[pair]
    method = seg.compute_and_differentiate if velocity else seg.compute
    value = np.asarray(method(jd1, jd2))
    if pair[0] == 3:
        value += epv(ep, 3, jd1, jd2, velocity)
    return value


def station_state(ep, time):
    earth, vel = epv(ep, 399, time.tdb.jd1, time.tdb.jd2, True)
    vel /= DAY
    local = time.location.get_gcrs_posvel(time)[0].xyz.to_value(u.km)
    # GCRS (TT-compatible) to TDB-compatible BCRS spatial vector to 1/c².
    sun = epv(ep, 10, time.tdb.jd1, time.tdb.jd2)
    external = GM[10] / norm(earth - sun)
    local = local * (1 + 6.969290134e-10 - 1.550519768e-8 - external/C**2)
    local -= vel * (np.sum(vel * local, axis=0) / (2*C**2))
    return earth + local


def norm(v):
    return np.sqrt(np.sum(v*v, axis=0))


def one_leg(ep, station, mercury, time, masses_km):
    distance = norm(mercury-station)
    delay_km = np.zeros_like(distance)
    for body, mu in masses_km.items():
        if body == 1:  # Archive reduction moved the reflector to the planet center.
            continue
        center = epv(ep, body, time.tdb.jd1, time.tdb.jd2)
        radii = norm(mercury-center) + norm(station-center)
        regularizer = 2*mu/C**2 if body == 10 else 0
        delay_km += (2*mu/C**2) * np.log1p(2*distance/(radii-distance+regularizer))
    return (distance + delay_km) / C


def predict(ep, data, masses_km, target_at=None):
    if target_at is None:
        def target_at(jd1, jd2, velocity=False):
            return epv(ep, 1, jd1, jd2, velocity)
    receive = data.time
    t3 = receive.tdb
    x3 = station_state(ep, receive)
    down = np.zeros(len(data.labels))
    for _ in range(6):
        jd2 = t3.jd2 - down/DAY
        target = target_at(t3.jd1, jd2)
        down = one_leg(ep, x3, target, receive, masses_km)
    bounce = t3.jd2 - down/DAY
    target = target_at(t3.jd1, bounce)
    up = down.copy()
    for _ in range(5):
        tx = Time(t3.jd1, bounce - up/DAY, format="jd", scale="tdb", location=data.tx_site)
        x1 = station_state(ep, tx)
        up = one_leg(ep, x1, target, tx, masses_km)
    clock = t3.delta_tdb_tt - tx.delta_tdb_tt
    elapsed = down + up - clock
    ndown = (target - x3) / norm(target-x3)
    nup = (target - x1) / norm(target-x1)
    # d(c * round trip / 2)/d(target position), allowing both solved epochs to move.
    _, v2 = target_at(t3.jd1, bounce, True)
    _, vearth = epv(ep, 399, tx.tdb.jd1, tx.tdb.jd2, True)
    v1 = vearth/DAY + tx.location.get_gcrs_posvel(tx)[1].xyz.to_value(u.km/u.s)
    dd = ndown / (1 + np.sum(ndown*v2/DAY, axis=0)/C)
    effective = nup + dd*(1 - np.sum(nup*v2/DAY, axis=0)/C)
    los = (effective/(1 - np.sum(nup*v1, axis=0)/C)/2).T
    return elapsed, (t3.jd1 - 2451545) + bounce, los


def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def reconstruct(kernels, out):
    iers.conf.auto_download = False
    data = load()
    rows = [dict(utc=t, transmit=tx, receive=rx, observed_roundtrip_s=f"{s:.12f}")
            for t, tx, rx, s in zip(data.labels, data.transmit, data.receive, data.observed)]
    for name in ("de421", "de430", "de440s"):
        with SPK.open(kernels / (name+".bsp")) as ep:
            elapsed, bounce, los = predict(ep, data, masses(name))
        residual = (elapsed - data.observed) * C * 500  # one-way equivalent metres
        for i, row in enumerate(rows):
            row[name+"_minus_observed_m"] = f"{residual[i]:.6f}"
            if name == "de430":
                row["de430_roundtrip_s"] = f"{elapsed[i]:.12f}"
            if name in ("de421", "de430"):
                row[name+"_bounce_tdb_days_j2000"] = f"{bounce[i]:.12f}"
                for k, val in zip("xyz", los[i]):
                    row[name+"_los_"+k] = f"{val:.15f}"
        print(name, "records, mean, rms (m)", len(residual), np.mean(residual), np.sqrt(np.mean(residual**2)))
    write_rows(out / "light_time.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernels", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    reconstruct(args.kernels, args.out)
