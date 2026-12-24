"""Palomar survey phase forecasts using a 2011 eclipse shape and four early clock readings."""

import argparse
import csv
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlencode
import xml.etree.ElementTree as ET

from . import archive, fraction, records

HERE = Path(__file__).parent
ORIGIN = 2455652.598
ZTF = "https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html"
DISCOVERY = "https://doi.org/10.1088/2041-8205/737/1/L23"


def curve(pdf, out):
    import numpy as np

    svg = out / "discovery4.svg"
    subprocess.run(["pdftocairo", "-f", "4", "-l", "4", "-svg", pdf, svg], check=True)
    (red,) = [
        p for p in ET.parse(svg).iter() if p.get("stroke", "").startswith("rgb(92.")
    ]
    pairs = np.array(
        list(map(float, re.findall(r"-?\d+(?:\.\d+)?", red.get("d"))))
    ).reshape(-1, 2)
    xs = np.unique(pairs[:, 0])
    ys = np.array([np.mean(pairs[pairs[:, 0] == x, 1]) for x in xs])
    x0, x1 = xs[0], xs[-1]
    phase = (xs - x0) / ((x1 - x0) / 2)
    # The long lower-panel ticks at Y=553.511719 and 500.363281 are 0 and -0.1.
    flux = (ys - 553.511719) / ((553.511719 - 500.363281) * 10)
    fine = np.arange(1024) / 1024
    first = np.interp(fine, phase, flux)
    second = np.interp(fine + 1, phase, flux)
    return (first + second) / 2, float(np.max(abs(first - second)))


def header_check(row, out):
    from urllib.request import Request, urlopen

    day = row["filefracday"]
    filename = f'ztf_{day}_{int(row["field"]):06d}_{row["filtercode"]}_c{int(row["ccdid"],0):02d}_o_q{int(row["qid"],0)}_sciimg.fits'
    url = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{day[:4]}/{day[4:8]}/{day[8:]}/{filename}"
    path = out / ("header-" + row["expid"] + ".txt")
    if not path.exists() and (HERE / "results" / path.name).exists():
        path.write_bytes((HERE / "results" / path.name).read_bytes())
    if not path.exists():
        with urlopen(
            Request(url, headers={"Range": "bytes=0-28799"}), timeout=45
        ) as src:
            buf = src.read(28800)
        cards = [
            buf[i : i + 80].decode("ascii", "replace") for i in range(0, len(buf), 80)
        ]
        end = next(i for i, c in enumerate(cards) if c[:8].strip() == "END")
        path.write_text("\n".join(cards[: end + 1]) + "\n")
    cards = {
        c[:8].strip(): c[10:].split("/")[0].strip().strip("'")
        for c in path.read_text().splitlines()
        if "=" in c[:10]
    }
    return dict(
        expid=row["expid"],
        url=url,
        header_mjd=float(cards["OBSMJD"]),
        catalog_mjd=float(row["mjd"]),
        shutter_open=cards["SHUTOPEN"],
        shutter_closed=cards["SHUTCLSD"],
        exposure_s=float(cards["EXPTIME"]),
    )


def prepare(out):
    import numpy as np
    from astropy import units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    pos = SkyCoord("06h51m33.338s", "+28d44m23.37s")
    source = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
    query = dict(
        POS=f"CIRCLE {pos.ra.deg:.9f} {pos.dec.deg:.9f} {2/3600:.9f}", FORMAT="csv"
    )
    raw = out / "ztf.csv"
    # Preserve the dated snapshot packaged with the study. A fresh query can include later releases.
    if not raw.exists() and (HERE / "results" / "ztf.csv").exists():
        raw.write_bytes((HERE / "results" / "ztf.csv").read_bytes())
    contents = archive.download(source + urlencode(query), raw)
    with raw.open() as f:
        allrows = list(csv.DictReader(f))
    rows = [
        r
        for r in allrows
        if 58197 <= float(r["mjd"]) < 60969 and int(r["catflags"]) == 0
    ]
    if len(set(r["expid"] for r in rows)) != len(rows):
        raise ValueError("Duplicated survey exposure")
    loc = EarthLocation.from_geodetic(-116.863 * u.deg, 33.357 * u.deg, 1706 * u.m)
    times = Time(
        [float(r["mjd"]) for r in rows], format="mjd", scale="utc", location=loc
    )
    start = times
    times = start + np.array([float(r["exptime"]) / 2 for r in rows]) * u.s
    bary = times.tdb + times.light_travel_time(pos, kind="barycentric")
    helio = times.utc.jd + times.light_travel_time(pos, kind="heliocentric").to_value(
        u.day
    )
    check = (helio - np.array([float(r["hjd"]) for r in rows])) * 86400
    archive.write_table(
        out / "survey-photometry.csv",
        ["expid", "oid", "band", "mjd", "bjd_tdb", "exp_s", "mag", "err", "lim"],
        (
            (
                r["expid"],
                r["oid"],
                r["filtercode"],
                r["mjd"],
                f"{b:.10f}",
                r["exptime"],
                r["mag"],
                r["magerr"],
                r["limitmag"],
            )
            for b, r in zip(bary.jd, rows, strict=True)
        ),
    )
    return dict(
        raw_rows=len(allrows),
        usable_rows=len(rows),
        raw_sha256=sha256(contents).hexdigest(),
        mjd_to_hjd_midpoint_offset_seconds=[
            float(
                np.median(
                    (
                        np.array([float(x["hjd"]) for x in rows])
                        - start.utc.jd
                        - start.light_travel_time(pos, kind="heliocentric").to_value(
                            u.day
                        )
                    )[np.array([float(x["exptime"]) == v for x in rows])]
                )
                * 86400
            )
            for v in (20, 30, 300)
        ],
        hjd_check_median_seconds=float(np.median(check)),
        hjd_check_max_seconds=float(np.max(abs(check))),
        nights=len(set(int(float(r["mjd"])) for r in rows)),
        query=source + urlencode(query),
    )


@cache
def clock_inputs():
    early, _, period, _, _ = records.eclipses.reduction("journal")
    return early, period


@cache
def early_clock(pdot):
    import numpy as np

    early, period = clock_inputs()
    n = np.array([r.epoch for r in early])
    w = np.array([1 / r.error**2 for r in early])
    origin = np.average(n, weights=w)
    y = np.array([r.seconds for r in early]) - 0.5 * period * pdot * (n - origin) ** 2
    t = np.average(y, weights=w)
    spread = (w * (n - origin) ** 2).sum()
    slope = (w * (n - origin) * (y - t)).sum() / spread
    display = float(records.eclipses.DISPLAY_PERIOD)
    return (
        origin,
        t + display * origin,
        display + slope,
        1 / w.sum() ** 0.5,
        1 / spread**0.5,
    )


class Survey:
    def __init__(self, path, template):
        import numpy as np

        d = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
        self.t = (d["bjd_tdb"] - ORIGIN) * 86400
        self.exposure = d["exp_s"]
        self.mag = d["mag"]
        self.err = d["err"]
        self.lim = d["lim"]
        self.oid = np.unique(d["oid"], return_inverse=True)[1]
        self.band = np.unique(d["band"], return_inverse=True)[1]
        self.filters = d["band"]
        self.mjd = d["mjd"]
        self.night = d["mjd"].astype(int)
        self.nights, self.nid = np.unique(self.night, return_inverse=True)
        self.depth = np.empty(len(d))
        self.weight = np.empty(len(d))
        for oid in np.unique(self.oid):
            sub = self.oid == oid
            self.depth[sub] = self.lim[sub] - np.median(self.mag[sub])
            self.weight[sub] = 1 / (np.median(self.err[sub]) ** 2 + 0.02**2)
        # Piecewise-linear periodic flux, integrated exactly over the finite shutter opening.
        self.template = np.r_[template, template[0]]
        self.nodes = np.linspace(0, 1, len(template) + 1)
        self.integral = np.r_[
            0, np.cumsum((self.template[1:] + self.template[:-1]) / (2 * len(template)))
        ]

    def primitive(self, x):
        import numpy as np

        n = len(self.nodes) - 1
        turns = np.floor(x)
        y = (x - turns) * n
        i = np.minimum(y.astype(int), n - 1)
        z = y - i
        return (
            turns * self.integral[-1]
            + self.integral[i]
            + (
                self.template[i] * z
                + 0.5 * (self.template[i + 1] - self.template[i]) * z * z
            )
            / n
        )

    def phase(self, pdot, z0=0.0, zp=0.0):
        import numpy as np

        epoch, t, p, st, sp = early_clock(pdot)
        t += z0 * st
        p += zp * sp
        dt = self.t - t
        dn = 2 * dt / (p + np.sqrt(p * p + 2 * p * pdot * dt))
        return (dn + epoch) % 1, p

    def model(self, pdot, z0=0.0, zp=0.0):
        import numpy as np

        phase, p = self.phase(pdot, z0, zp)
        w = self.exposure / p
        f = (self.primitive(phase + w / 2) - self.primitive(phase - w / 2)) / w
        return -2.5 * np.log10(1 + f)

    def fitted(self, x, train, weight):
        """One zero per catalogue object. One positive colour amplitude per passband."""
        import numpy as np

        a = self.oid
        b = self.band
        w = weight * train
        sums = np.bincount(a, weights=w, minlength=max(a) + 1)
        safe = np.maximum(sums, 1e-20)
        mx = np.bincount(a, weights=w * x, minlength=len(sums)) / safe
        my = np.bincount(a, weights=w * self.mag, minlength=len(sums)) / safe
        xc = x - mx[a]
        yc = self.mag - my[a]
        numer = np.bincount(b, weights=w * xc * yc, minlength=max(b) + 1)
        denom = np.bincount(b, weights=w * xc**2, minlength=max(b) + 1)
        slope = np.maximum(0, numer / np.maximum(denom, 1e-20))
        return my[a] + slope[b] * xc, my[a], slope

    def score(self, pdot, select=None):
        import numpy as np

        x = self.model(pdot)
        keep = np.ones(len(x), bool) if select is None else select
        predictions = np.empty(len(x))
        null = np.empty(len(x))
        slopes = []
        for parity in (0, 1):
            test = self.night % 2 == parity
            pred, base, s = self.fitted(x, (~test) & keep, self.weight)
            predictions[test] = pred[test]
            null[test] = base[test]
            slopes.append(s.tolist())
        diff = self.weight * ((self.mag - null) ** 2 - (self.mag - predictions) ** 2)
        bynight = np.bincount(
            self.nid, weights=keep * diff, minlength=len(self.nights)
        )[np.bincount(self.nid, weights=keep, minlength=len(self.nights)) > 0]
        se = float(np.std(bynight, ddof=1) * np.sqrt(len(bynight)))
        return dict(
            n=int(keep.sum()),
            nights=len(bynight),
            improvement=float(bynight.sum()),
            night_se=se,
            z=float(bynight.sum() / se) if se else 0.0,
            slopes=slopes,
            rms_mag=float(np.mean((self.mag[keep] - predictions[keep]) ** 2) ** 0.5),
        )

    def likelihood(self, pdot, z0, zp, select=None, weight=None):
        import numpy as np

        weight = self.weight if weight is None else weight
        x = self.model(pdot, z0, zp)
        keep = np.ones(len(x), bool) if select is None else select
        pred, _, _ = self.fitted(x, keep, weight)
        return float(((self.mag - pred) ** 2 * weight * keep).sum() + z0 * z0 + zp * zp)


def scan(survey, select=None):
    """Search all rate minima over [-22,+2] in 10^-12 and vary both early clock coefficients."""
    import numpy as np
    from scipy.optimize import minimize

    rates = np.linspace(-22.0, 2.0, 481)
    grid = [
        min(survey.likelihood(d * 1e-12, 0, z, select) for z in (-2, 0, 2))
        for d in rates
    ]
    candidates = []
    for i in range(len(rates)):
        if (i and grid[i] > grid[i - 1]) or (
            i + 1 < len(grid) and grid[i] > grid[i + 1]
        ):
            continue

        def objective(x):
            return survey.likelihood(x[0] * 1e-12, x[1], x[2], select)

        for z in (-2, 0, 2):
            opt = minimize(
                objective,
                [rates[i], 0, z],
                method="Nelder-Mead",
                bounds=[(-22, 2), (-5, 5), (-5, 5)],
                options=dict(
                    maxiter=320,
                    initial_simplex=[
                        [rates[i], 0, z],
                        [min(2, rates[i] + 0.03) if rates[i] < 2 else 1.97, 0, z],
                        [rates[i], 0.25, z],
                        [rates[i], 0, z + 0.25],
                    ],
                ),
            )
            if not candidates or all(abs(opt.x[0] - v[0]) > 0.15 for v in candidates):
                candidates.append([*map(float, opt.x), float(opt.fun)])
            else:
                j = min(
                    range(len(candidates)),
                    key=lambda j: abs(opt.x[0] - candidates[j][0]),
                )
                if opt.fun < candidates[j][-1]:
                    candidates[j] = [*map(float, opt.x), float(opt.fun)]
    return sorted(candidates, key=lambda row: row[-1])


def uncertainty(survey, modes):
    import numpy as np
    from scipy.optimize import minimize

    rng = np.random.default_rng(20261204)
    base = np.array(modes[0][:3])

    def local(optimal, select=None, weight=None, zeros=(0, 0)):
        def obj(x):
            return (
                survey.likelihood(x[0] * 1e-12, x[1], x[2], select, weight)
                - x[1] ** 2
                - x[2] ** 2
                + (x[1] - zeros[0]) ** 2
                + (x[2] - zeros[1]) ** 2
            )

        start = np.array(optimal)
        simplex = [
            start,
            start + [0.05, 0, 0],
            start + [0, 0.5, 0],
            start + [0, 0, 0.4],
        ]
        opt = minimize(
            obj,
            start,
            method="Nelder-Mead",
            bounds=[(-22, 2), (-6, 6), (-6, 6)],
            options=dict(
                initial_simplex=simplex, xatol=0.001, fatol=0.0002, maxiter=240
            ),
        )
        return list(map(float, opt.x)) + [float(opt.fun)]

    samples = []
    for _ in range(384):
        counts = rng.multinomial(
            len(survey.nights), np.ones(len(survey.nights)) / len(survey.nights)
        )
        w = survey.weight * counts[survey.nid]
        zeros = rng.standard_normal(2)

        def trial_fit(m):
            d, a, b = m[:3]
            return (
                survey.likelihood(d * 1e-12, a, b, weight=w)
                - a * a
                - b * b
                + (a - zeros[0]) ** 2
                + (b - zeros[1]) ** 2
            )

        initial = min(modes, key=trial_fit)[:3]
        samples.append(local(initial, weight=w, zeros=zeros)[0])
    controls = {
        key: local(base, select, weight)
        for key, select, weight in (
            ("g_band", survey.filters == "zg", None),
            ("r_band", survey.filters == "zr", None),
            ("deep", survey.depth >= 0.7, None),
            ("deep_one_mag", survey.depth >= 1, None),
            ("early", survey.mjd < 59500, None),
            ("late", survey.mjd >= 59500, None),
            ("30_seconds", survey.exposure == 30, None),
            ("individual_errors", None, 1 / (survey.err**2 + 0.02**2)),
        )
    }
    phases = {}
    for shift in (-2.0, 2.0):
        survey.t += shift
        phases[str(shift)] = local(base)
        survey.t -= shift
    return dict(
        replicates=len(samples),
        seed=20261204,
        percentiles_2p5_50_97p5=np.percentile(samples, [2.5, 50, 97.5]).tolist(),
        sd=float(np.std(samples, ddof=1)),
        other_branch_replicates=int(sum(abs(x - base[0]) > 1.5 for x in samples)),
        controls=controls,
        clock_shift_seconds=phases,
    )


def survey_only(survey, solution):
    """Refit the local survey branch with both phase and linear period free at its midpoint."""
    import numpy as np
    from scipy.optimize import minimize

    rate, z0, zp, _ = solution
    epoch, t, p, st, sp = early_clock(rate * 1e-12)
    t += z0 * st
    p += zp * sp
    mean = survey.t.mean()
    dt = mean - t
    cycles = 2 * dt / (p + np.sqrt(p * p + 2 * p * rate * 1e-12 * dt))
    phase = (epoch + cycles) % 1
    reference_period = p * (1 + rate * 1e-12 * cycles)

    def value(x):
        d, offset, dp = x
        period = reference_period + dp * 1e-6
        elapsed = survey.t - mean - offset
        u = (
            phase
            + 2
            * elapsed
            / (period + np.sqrt(period**2 + 2 * period * d * 1e-12 * elapsed))
        ) % 1
        w = survey.exposure / period
        flux = (survey.primitive(u + w / 2) - survey.primitive(u - w / 2)) / w
        shape = -2.5 * np.log10(1 + flux)
        pred, _, _ = survey.fitted(shape, np.ones(len(w), bool), survey.weight)
        return float(np.sum(survey.weight * (pred - survey.mag) ** 2))

    def fit(d, free):
        def obj(x):
            return value(x if free else [d, *x])

        start = [d, 0.0, 0.0] if free else [0.0, 0.0]
        steps = [0.1, 0.5, 1.0] if free else [0.5, 1.0]
        opt = minimize(
            obj,
            start,
            method="Nelder-Mead",
            options=dict(
                initial_simplex=[start, *[start + b for b in np.diag(steps)]],
                maxiter=400,
            ),
        )
        return list(map(float, opt.x)) + [float(opt.fun)]

    return dict(
        local_best=fit(rate, True),
        fixed_rates={str(d): fit(d, False) for d in (-4.0, -7.8, -8.19, -9.0)},
    )


def main():
    import numpy as np

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--discovery", required=True, type=Path)
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    result = prepare(out)
    template, diff = curve(args.discovery, out)
    with (out / "ztf.csv").open() as f:
        raw = list(csv.DictReader(f))
    result["header_checks"] = [
        header_check(
            next(
                r for r in raw if float(r["exptime"]) == v and int(r["catflags"]) == 0
            ),
            out,
        )
        for v in (30,)
    ]
    result["template_repeat_max_flux"] = diff
    archive.write_table(
        out / "eclipse-shape.csv",
        ["phase", "delta_flux"],
        ((i / len(template), round(v, 10)) for i, v in enumerate(template)),
    )
    survey = Survey(out / "survey-photometry.csv", np.round(template, 10))
    _, _, p, _, _ = records.eclipses.reduction("journal")
    rates = fraction.j0651_central_rates(p)
    result["rates"] = rates
    result["checks"] = {
        k: {
            sel: survey.score(v, m)
            for sel, m in (
                ("all", None),
                ("g", survey.filters == "zg"),
                ("r", survey.filters == "zr"),
                ("i", survey.filters == "zi"),
                ("deep", survey.depth >= 0.7),
                ("first", survey.mjd < 59500),
                ("last", survey.mjd >= 59500),
            )
        }
        for k, v in rates.items()
    }
    result["early"] = list(early_clock(0))
    result["scan"] = scan(survey)
    result["survey_only"] = survey_only(survey, result["scan"][0])
    result["uncertainty"] = uncertainty(survey, result["scan"])
    (out / "survey-fit.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
