"""One station clock, five rotating reflectors and three distinct light-path events."""

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation
from astropy.time import Time
from scipy.spatial.transform import Rotation

from gravity.orbits.mercury.ranges import DAY, C, epv, masses

from .normal_points import split_relative

MU = masses("de421")
SITE = np.array([-1463998.859, -5166632.763, 3435012.766])  # tables 6.1–2, J2000 m
SITE_RATE = np.array([-0.014, 0.001, 0.009])  # m/yr
REFLECTORS = (
    np.array(
        [
            [1591967.923, 690698.118, 21003.312],
            [1114292.387, -781299.33, 1076058.31],
            [1652689.795, -520999.212, -109731.020],
            [1554679.329, 98094.120, 765004.914],
            [1339364.890, 801870.780, 756358.447],
        ]
    )
    / 1000
)
STATIC_M = np.array(
    [
        [0.3724, -0.0041, -0.1482],
        [0.058, -0.1324, 0.1497],
        [0.4196, 0.0233, 0.1162],
        [0.3438, -0.1600, -0.0229],
        [0.1926, -0.1173, -0.1610],
    ]
)


def length(x):
    return np.linalg.norm(x, axis=-1, keepdims=True)


def inner(a, b):
    return np.sum(a * b, axis=-1, keepdims=True)


def unit(x):
    return x / length(x)


def tide(site, source, mass_ratio, radius, h, l):
    """Degree-two elastic displacement in km. Inputs are body-centered km vectors."""
    n, s = unit(site), unit(source)
    cos = inner(n, s)
    return (
        mass_ratio
        * radius
        * (radius / length(source)) ** 3
        * (h * (1.5 * cos**2 - 0.5) * n + 3 * l * cos * (s - cos * n))
    )


def tide_free_reflectors():
    radial = unit(REFLECTORS)
    east = unit(np.cross([0, 0, 1], radial))
    north = np.cross(radial, east)
    return (
        REFLECTORS
        - (
            radial * STATIC_M[:, 0:1]
            + north * STATIC_M[:, 1:2]
            + east * STATIC_M[:, 2:3]
        )
        / 1000
    )


def atmosphere(
    sin_elev, pressure, temp, humidity, latitude, height, wavelength_um=0.532
):
    """Mendes–Pavlis wavelength-dependent zenith delay and FCULa mapping. Output in km."""
    nu = 1 / wavelength_um**2
    fh = (
        0.01
        * 0.99995995
        * (
            19990.975 * (238.0185 + nu) / (238.0185 - nu) ** 2
            + 579.55174 * (57.362 + nu) / (57.362 - nu) ** 2
        )
    )
    fw = 0.003101 * (
        295.235 + 3 * 2.6422 * nu - 5 * 0.032380 * nu**2 + 7 * 0.004028 * nu**3
    )
    fs = 1 - 0.00266 * np.cos(2 * latitude) - 0.00000028 * height
    vapor = (
        humidity
        / 100
        * 6.1121
        * np.exp((18.678 - temp / 234.5) * temp / (257.14 + temp))
    )
    zenith = (
        0.002416579 * fh * pressure + 0.0001 * (5.316 * fw - 3.759 * fh) * vapor
    ) / fs
    a = (
        0.00121008
        + 0.0000017295 * temp
        + 0.00003191 * np.cos(latitude)
        - 0.000000018478 * height
    )
    b = (
        0.00304965
        + 0.000002346 * temp
        - 0.0001035 * np.cos(latitude)
        - 0.00000001856 * height
    )
    c = (
        0.068777
        + 0.00001972 * temp
        - 0.003458 * np.cos(latitude)
        + 0.000000106 * height
    )
    if np.any(sin_elev <= 0):
        raise ValueError("A lunar target is below the calibrated station horizon")
    return (
        zenith
        / 1000
        * (1 + a / (1 + b / (1 + c)))
        / (sin_elev + a / (sin_elev + b / (sin_elev + c)))
    )


class Geometry:
    def __init__(
        self,
        ep,
        pck,
        points,
        *,
        site_xyz=SITE,
        site_velocity=SITE_RATE,
        wavelength_um=0.532,
    ):
        self.ep, self.pck = ep, pck
        utc = Time([r.utc for r in points], format="isot", scale="utc")
        xyz = site_xyz + (utc.tt.jyear - 2000)[:, None] * site_velocity
        self.site = EarthLocation.from_geocentric(*xyz.T, unit=u.m)
        self.tx = Time(
            utc.jd1, utc.jd2, format="jd", scale="utc", location=self.site
        ).tdb
        self.epoch = (self.tx.jd1 - 2451545.0) + self.tx.jd2
        self.reflectors = tide_free_reflectors()[[r.target for r in points]]
        self.weather = (
            np.array([r.pressure_hpa for r in points]),
            np.array([r.temperature_c for r in points]),
            np.array([r.humidity_pct for r in points]),
            self.site.lat.rad,
            self.site.height.to_value(u.m),
            wavelength_um,
        )
        # Earth normal to the reference ellipsoid, obtained by transforming a small vertical baseline.
        self.top = EarthLocation.from_geodetic(
            self.site.lon, self.site.lat, self.site.height + 1 * u.km
        )
        self.tx_local = self.station_basis(self.tx)
        self.center_time = Time(
            self.tx.jd1,
            self.tx.jd2 + 2.6 / DAY,
            format="jd",
            scale="tdb",
            location=self.site,
        )
        self.rx_local = self.station_basis(self.center_time)

    def station_basis(self, time):
        pos, vel = self.site.get_gcrs_posvel(time)
        p, v = pos.xyz.to_value(u.km).T, vel.xyz.to_value(u.km / u.s).T
        normal = self.top.get_gcrs_posvel(time)[0].xyz.to_value(u.km).T - p
        return p, v, unit(normal)

    def centers(self, relative, elapsed):
        jd2 = self.tx.jd2 + elapsed / DAY
        emb = epv(self.ep, 3, self.tx.jd1, jd2).T
        sun = epv(self.ep, 10, self.tx.jd1, jd2).T
        r = relative(self.epoch + elapsed / DAY)
        earth, moon = split_relative(emb, r, MU[399], MU[301])
        return earth, moon, sun, r

    def baseline(self, days):
        a, b = self.ep[3, 301], self.ep[3, 399]
        return (a.compute(2451545.0, days) - b.compute(2451545.0, days)).T

    def telescope(self, centers, elapsed, transmit, earth_velocity):
        earth, _moon, sun, r = centers
        pos, vel, normal = self.tx_local if transmit else self.rx_local
        dt = 0 if transmit else (elapsed - 2.6)[:, None]
        # Expand around reception to sub-millimetre accuracy over the remaining <0.4 s.
        spin = np.array([0, 0, 7.292115e-5])
        p = pos + vel * dt + 0.5 * np.cross(spin, vel) * dt**2
        up = unit(normal + np.cross(spin, normal) * dt)
        p += tide(pos, r, MU[301] / MU[399], 6378.1363, 0.6078, 0.0847)
        p += tide(pos, sun - earth, MU[10] / MU[399], 6378.1363, 0.6078, 0.0847)
        # GCRS (TT-compatible) to TDB-compatible BCRS, to first post-Newtonian order.
        scale = (
            1 + 6.969290134e-10 - 1.550519768e-8 - MU[10] / length(earth - sun) / C**2
        )
        offset = p * scale - earth_velocity * inner(earth_velocity, p) / (2 * C**2)
        return earth + offset, up

    def reflector(self, centers, up, attitude=None):
        _earth, moon, sun, r = centers
        if attitude is None:
            angle = (
                self.pck.segments[0]
                .compute(self.tx.jd1, self.tx.jd2 + up / DAY, False)
                .T
            )
            rotation = Rotation.from_euler("ZXZ", angle)
        else:
            rotation = attitude(self.epoch + up / DAY)
        pos = rotation.apply(self.reflectors)
        pos += tide(pos, -r, MU[399] / MU[301], 1738, 0.0379, 0.0105)
        pos += tide(pos, sun - moon, MU[10] / MU[301], 1738, 0.0379, 0.0105)
        return moon + pos

    def leg(self, station, normal, target, station_centers, target_centers, gamma):
        vector = target - station
        distance = length(vector)[:, 0]
        delay = np.zeros_like(distance)
        for mu, a, b in zip(
            (MU[399], MU[301], MU[10]), station_centers[:3], target_centers[:3]
        ):
            radii = (length(station - a) + length(target - b))[:, 0]
            delay += (
                (1 + gamma) * mu / C**2 * np.log1p(2 * distance / (radii - distance))
            )
        delay += atmosphere(inner(unit(vector), normal)[:, 0], *self.weather)
        return (distance + delay) / C

    def predict(self, relative, gamma=1.0, attitude=None):
        src = self.centers(relative, 0)
        # Annual barycentric velocity plus the propagated lunar recoil, evaluated at launch.
        emb_v = (
            self.ep[0, 3].compute_and_differentiate(self.tx.jd1, self.tx.jd2)[1].T / DAY
        )
        local_v = (relative(self.epoch + 1 / DAY) - relative(self.epoch - 1 / DAY)) / 2
        earth_velocity = emb_v - MU[301] / (MU[399] + MU[301]) * local_v
        station, normal = self.telescope(src, 0, True, earth_velocity)
        up = np.full(len(self.epoch), 1.3)
        for _ in range(5):
            bounce = self.centers(relative, up)
            target = self.reflector(bounce, up, attitude)
            up = self.leg(station, normal, target, src, bounce, gamma)
        bounce = self.centers(relative, up)
        target = self.reflector(bounce, up, attitude)
        down = up.copy()
        for _ in range(5):
            receive = self.centers(relative, up + down)
            rx, zenith = self.telescope(receive, up + down, False, earth_velocity)
            down = self.leg(rx, zenith, target, receive, bounce, gamma)
        rx_time = Time(
            self.tx.jd1,
            self.tx.jd2 + (up + down) / DAY,
            format="jd",
            scale="tdb",
            location=self.site,
        )
        clock = rx_time.delta_tdb_tt - self.tx.delta_tdb_tt
        los = (unit(target - station) + unit(target - rx)) / 2
        return up + down - clock, self.epoch + up / DAY, los
