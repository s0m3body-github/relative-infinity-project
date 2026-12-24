"""Prepare the six-year DDH design and phase residuals at the released solution."""

from pathlib import Path
import os
import io
import hashlib
import numpy as np
from astropy.utils import iers
from astropy import units as u
from loguru import logger
from pint import solar_system_ephemerides as solar
from pint.models import get_model
from pint.toa import get_TOAs
from pint.residuals import Residuals
from .verify import BUILD


def prepare():
    for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
        sha, name = line.split()
        with (BUILD / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError(f"changed {name}")
    logger.remove()
    import sys

    logger.add(sys.stderr, level="WARNING")
    iers.conf.auto_download = False
    os.environ["PINT_CLOCK_OVERRIDE"] = str((BUILD / "clocks").resolve())
    solar.load_kernel("DE435", path=BUILD.resolve())
    lines = (BUILD / "archive.par").read_text().splitlines()
    # Read weights once from the .tim file. The .par lists two copies.
    base = get_model(
        io.StringIO(
            "\n".join(l for l in lines if not l.startswith(("T2EFAC", "TRES", "CHI2R")))
            + "\n"
        ),
        allow_tcb=True,
    )
    fac = {}
    rows = []
    for line in (BUILD / "archive.tim").read_text().splitlines():
        p = line.split()
        if not p or p[0] == "C":
            continue
        if p[0] == "T2EFAC":
            fac[p[2]] = float(p[3])
        if p[0] == "GLOBAL_EFAC":
            global_factor = float(p[1])
        if len(p) >= 7:
            rows.append(p)
    if len(rows) != 23627:
        raise ValueError("arrivals")
    w = np.array([global_factor * fac[p[6]] for p in rows])
    # PINT normalizes flag names to lowercase.
    text = (
        "FORMAT 1\n"
        + "\n".join(" ".join(p).replace("-COMBO", "-combo") for p in rows)
        + "\n"
    )
    base.DTH.value = 0.0
    base.DTH.frozen = False
    print(base.free_params, base.GAMMA, base.PBDOT)
    ts = get_TOAs(
        io.StringIO(text), model=base, include_bipm=False, ephem="DE435", planets=True
    )
    print("read", len(ts))
    resid = Residuals(ts, base, subtract_mean=False)
    y = resid.time_resids.to_value(u.s)
    print("range", min(y), max(y), np.std(y))
    d, names, _ = base.designmatrix(ts)
    print(names, d.shape)
    from .arrivals import verified

    delay = base.delay(ts, cutoff_component="BinaryDDH", include_last=False)
    if "--epochs" in sys.argv:
        # Time at the barycentre before removing the pulsar's internal orbit.
        bat = ts.table["tdbld"].data - delay.to_value(u.day)
        np.save(BUILD / "barycentric.npy", np.array(bat, dtype=float))

    def derivative(k, h):
        param = getattr(base, k)
        saved = param.value

        def predict(val):
            param.value = saved + val
            return base.binarymodel_delay(ts, delay).to_value(u.s).copy()

        try:
            return np.array((predict(h) - predict(-h)) / (2 * h), float)
        finally:
            param.value = saved

    d = d.copy()
    raw_design = d.copy()
    for k, h in [
        ("STIGMA", 1e-5),
        ("DTH", 1e-5),
        ("H3", 1e-7),
        ("GAMMA", 1e-6),
        ("PBDOT", 1e-14),
        ("A1", 1e-5),
        ("ECC", 1e-6),
    ]:
        raw = d[:, names.index(k)]
        coarse, fine = derivative(k, h), derivative(k, h / 2)
        print(
            k,
            float(raw @ fine / (fine @ fine)),
            float(np.linalg.norm(raw - fine) / np.linalg.norm(fine)),
            float(np.linalg.norm(coarse - fine) / np.linalg.norm(fine)),
        )
        factor = {"DTH": float(base.ECC.value), "STIGMA": 4.9254909476412675e-6}.get(
            k, 1
        )
        d[:, names.index(k)] = verified(raw, coarse, fine, factor)
    from .beam import responses

    for k in ("A0", "B0"):
        getattr(base, k).value = 0.0
    base.binarymodel_delay(ts, delay)
    instance = base.components["BinaryDDH"].binary_instance
    om = instance.omega().to_value(u.rad).astype(float)
    nu = instance.nu().to_value(u.rad).astype(float)
    response = responses(om, nu, base.ECC.value)
    for name, col in zip(("A0", "B0"), response):
        np.testing.assert_allclose(col, derivative(name, 1e-5), atol=2e-8, rtol=0.0)
    idx = ts.table["index"]
    errors = ts.get_errors().to_value(u.s)
    groups = np.array([p[6] for p in rows])[idx]
    np.testing.assert_allclose(
        errors, np.array([float(p[3]) * 1e-6 for p in rows])[idx]
    )
    np.savez(
        BUILD / "arrivals.npz",
        response=np.array(response, dtype=float),
        y=y.astype(float),
        d=d.astype(float),
        raw=raw_design.astype(float),
        names=names,
        sigma=errors,
        weights=w[idx],
        group=groups,
        mjd=ts.get_mjds().value,
        params=[float(getattr(base, n).value) if n != "Offset" else 0 for n in names],
    )

    from .arrivals import project

    order = [j for j, k in enumerate(names) if k != "DTH"] + [names.index("DTH")]
    out = project(np.asarray(d[:, order], float), np.asarray(y, float), errors * w[idx])
    import copy

    for pars in (out["conditional"], out["estimate"]):
        model = copy.deepcopy(base)
        for j, diff in zip(order, pars):
            if names[j] != "Offset":
                param = getattr(model, names[j])
                param.value += diff
        exact = Residuals(ts, model, subtract_mean=False).time_resids.to_value(u.s)
        expect = y - d[:, order[: len(pars)]] @ pars
        discrepancy = exact - expect
        weight = (errors * w[idx]) ** -2
        discrepancy -= np.average(discrepancy, weights=weight)
        if (
            np.linalg.norm(discrepancy * np.sqrt(weight)) > 0.005
            or max(abs(discrepancy)) > 8e-9
        ):
            raise ArithmeticError("repeat the nonlinear timing fit")
        print(
            "nonlinear",
            len(pars),
            float(np.linalg.norm(discrepancy * np.sqrt(weight))),
            float(max(abs(discrepancy)) * 1e6),
        )
    if "--moving" in sys.argv:
        from .nonlinear import check

        check(base, ts, delay)


if __name__ == "__main__":
    prepare()
