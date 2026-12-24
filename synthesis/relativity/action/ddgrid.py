"""Direct DDH design at the Figure 2 reception epochs. Run with the PINT environment."""

import numpy as np
from . import tracks as t, graphic, beam
from astropy import units as u
from loguru import logger
from pint.models.stand_alone_psr_binaries.DDH_model import DDHmodel

OUTPUT = t.BUILD / "ddgrid.npz"


def dd(times):
    logger.remove()
    model = DDHmodel()
    vals = {
        k: np.longdouble(v)
        for row in (t.BUILD / "archive.par")
        .read_text()
        .replace("STIG ", "STIGMA ")
        .splitlines()
        if row.split() and row.split()[0] in t.COLS[2:]
        for k, v in [row.split()[:2]]
    }
    vals["DTH"] = np.longdouble(0)
    assert set(vals) == set(t.COLS[2:])
    model.update_input(barycentric_toa=times.astype(np.longdouble) * u.day, **vals)

    def derivative(k, h):
        def calc(sign):
            model.update_input(**{k: vals[k] + sign * np.longdouble(h)})
            return model.DDdelay().to_value(u.s)

        dy = (calc(1) - calc(-1)) / (2 * h)
        model.update_input(**{k: vals[k]})
        return np.array(dy, float)

    h = [
        1.0e-5,
        1.0e-6,
        1.0e-10,
        1.0e-7,
        1.0e-4,
        1.0e-4,
        1.0e-6,
        1.0e-5,
        1.0e-5,
        1.0e-7,
        1.0e-13,
    ]
    columns = []
    for k, step, scale in zip(t.COLS[2:], h, t.UNIT[2:]):
        x = derivative(k, step)
        y = derivative(k, step / 2)
        err = np.linalg.norm(x - y) / np.linalg.norm(y)
        print(k, err, flush=True)
        if err > 1.0e-4:
            raise ValueError(k)
        columns.append(y * scale)
    return np.array(columns).T, beam.responses(
        model.omega().to_value(u.rad).astype(float),
        model.nu().to_value(u.rad).astype(float),
        float(vals["ECC"]),
    )


if __name__ == "__main__":
    with np.load(graphic.CACHE) as g:
        times = np.r_[
            graphic.tcb(), g["meerL"][:, 0], g["meerS"][:, 0], g["laterGBT"][:, 0]
        ]
    design, response = dd(times)
    with np.load(t.BUILD / "arrivals.npz") as a:
        _, obs, _, _ = t.arrays(a)
        ref = np.column_stack((obs[:, 2:], a["response"].T))
        cmp = np.column_stack((design, np.array(response).T))[: len(obs)]
        err = np.linalg.norm(ref - cmp, axis=0) / np.linalg.norm(ref, axis=0)
        print("replay", err)
        if np.max(err) > 5.0e-4:
            raise ValueError("published ephemeris comparison")
    np.savez(OUTPUT, design=design, response=response, times=times)
