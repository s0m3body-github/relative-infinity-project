"""Refit the 41 released topocentric pulse times, allowing the orbital decay to float."""

from copy import deepcopy
import shutil

import astropy.units as u
import numpy as np
from pint import solar_system_ephemerides as solar
from pint.fitter import WLSFitter
from pint.models import get_model
from pint.observatory import get_observatory
from pint.observatory.topo_obs import TopoObs
from pint.toa import get_TOAs

from . import orbit


def clock_preparations(raw, directory):
    """Two plateau-preserving choices for the out-of-order jump, and simple sorting."""
    lines = raw.read_text().splitlines()
    comments = [s for s in lines if s.startswith("#")]
    pairs = [s.split() for s in lines if s.strip() and not s.startswith("#")]
    for name in ("early", "late", "sorted"):
        data = [row.copy() for row in pairs]
        if name == "early":
            edit = {"58106.999999": "58105.999997", "58107.000000": "58105.999998"}
        elif name == "late":
            edit = {"58105.999999": "58107.000001", "58106.000000": "58107.000002"}
        else:
            edit = {}
        for row in data:
            row[0] = edit.get(row[0], row[0])
        data.sort(key=lambda row: float(row[0]))
        target = directory / f"mo-{name}.clk"
        target.write_text("\n".join(comments + [" ".join(row) for row in data]) + "\n")


def fit(base, toas, mass=None, free_decay=True, pbdot=None):
    model = deepcopy(base)
    if mass is not None:
        model.M2.value = mass
        model.SINI.value = np.sin(orbit.tilt(mass))
    else:
        model.SINI.value = 0.0
    model.PBDOT.frozen = not free_decay
    if pbdot is not None:
        model.PBDOT.value = pbdot
    fitter = WLSFitter(toas, model)
    fitter.fit_toas(maxiter=5)
    y = fitter.model
    out = dict(
        chi2=float(fitter.resids.chi2),
        dof=int(fitter.resids.dof),
        wrms_us=float(fitter.resids.rms_weighted().to_value(u.us)),
        x_s=y.A1.value,
        x_sd_s=y.A1.uncertainty_value,
        pbdot=y.PBDOT.value,
        pbdot_sd=y.PBDOT.uncertainty_value if free_decay else None,
        eta=y.EPS1.value,
        eta_sd=y.EPS1.uncertainty_value,
        kappa=y.EPS2.value,
        kappa_sd=y.EPS2.uncertainty_value,
    )
    return fitter, out


def run(data, work):
    work.mkdir(parents=True, exist_ok=True)
    clock_preparations(data / "mo2gps.clk", work)
    gps = data / "gps2utc.clk"
    if gps.resolve() != (work / gps.name).resolve():
        shutil.copyfile(gps, work / gps.name)
    from astropy.utils import iers

    iers.conf.auto_download = False
    loc = get_observatory("most").earth_location_itrf()
    solar.load_kernel("DE405", path=work.resolve())
    base = get_model(data / "utmost.par")
    base.SINI.value = 0.0
    compare = {}
    for name in ("early", "late", "sorted"):
        TopoObs(
            "most",
            aliases=["mo"],
            location=loc,
            clock_dir=str(work.resolve()),
            clock_file=[f"mo-{name}.clk", "gps2utc.clk"],
            clock_fmt="tempo2",
            apply_gps2utc=False,
            overwrite=True,
        )
        ts = get_TOAs(
            data / "utmost.tim",
            model=base,
            include_bipm=False,
            ephem="DE405",
            planets=False,
        )
        _, same = fit(base, ts, free_decay=False)
        _, published_rate = fit(base, ts, free_decay=False, pbdot=-2.73e-13)
        baseline, free = fit(base, ts)
        mass_fits = [fit(base, ts, mass=m)[1] for m in orbit.MASSES]
        # Hold every nuisance at its common fitted value before differencing the two signals.
        delays = []
        for mass in orbit.MASSES:
            m = deepcopy(baseline.model)
            m.M2.value = mass
            m.SINI.value = np.sin(orbit.tilt(mass))
            delays.append(
                m.binarymodel_delay(
                    ts, m.delay(ts, cutoff_component="BinaryELL1", include_last=False)
                ).to_value(u.s)
            )
        sigma = ts.get_errors().to_value(u.s)
        x, cols, _ = baseline.model.designmatrix(ts)
        x = np.asarray(x / sigma[:, None], dtype=float)
        # Scale the columns before solving to preserve small timing derivatives.
        x /= np.linalg.norm(x, axis=0)
        diff = np.array((delays[1] - delays[0]) / sigma, dtype=float)
        resid = diff - x @ np.linalg.lstsq(x, diff, rcond=None)[0]
        compare[name] = dict(
            as_released=same,
            decay_2013=published_rate,
            free_no_shapiro=free,
            by_mass=mass_fits,
            n=len(ts),
            fitted_terms=cols,
            separation_sigma=float(np.linalg.norm(resid)),
            light_minus_heavy_chi2=mass_fits[1]["chi2"] - mass_fits[0]["chi2"],
        )
    return compare
