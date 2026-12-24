"""Try a single optical displacement at the measured central rate."""

import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from ...photometry import fits
from ...photometry.common import model
from . import energy as e
from .energy import previous as p, r

HERE = Path(__file__).parent
DATA = [json.loads(line) for line in (HERE / "central.jsonl").read_text().splitlines()]
ARCHIVE = json.loads((HERE / "replay.json").read_bytes())
GRID = dict(
    setting=fits.GRID["setting"], radius=fits.GRID["radius"], shape=list(fits.SHAPES)
)
SOURCES = {
    **e.SOURCES,
    **{
        path: sha(HERE / path)
        for path in (
            "radius.py",
            "test_radius.py",
            "radius.md",
            "central.jsonl",
            "replay.json",
        )
    },
}
MIN, MAX = 0.0122, 0.0162


def physical(z):
    return r.b.geometry(z[9], z[10], *z[:3])


def adjusted(z, h):
    x = list(z)
    axis = r.b.geometry(z[9], z[10], 1.0, 1.0, z[2])[2]
    x[1] = h / axis
    return x


def shift(base, margin):
    if margin(base) >= 0:
        return base
    found = []
    for end in (MIN + 1e-12, MAX - 1e-12):
        direction = np.sign(end - base)
        misses = base
        steps = sorted(
            {min(abs(end - base), 0.001 * 2.0**i) for i in range(-18, 1)}
            | {abs(end - base)}
        )
        for step in steps:
            h = base + direction * step
            if margin(h) < 0:
                misses = h
                continue
            for _ in range(32):
                mid = (misses + h) * 0.5
                if margin(mid) >= 0:
                    h = mid
                else:
                    misses = mid
            found.append(h)
            break
    return min(found, key=lambda y: abs(y - base), default=None)


def residuals(data, params, z, coef=None):
    th, k = np.array(z[:10]), z[10]
    if coef is None:
        _, coef = data.evaluate(th, k, params)
    flux = data.design_matrix(th, k, params) @ coef
    residual = np.r_[
        ((data.y - flux) / data.sd)[data.use], (th[9] - data.rv_centre) / data.rv_sd
    ]
    return float(residual @ residual), residual.tolist(), coef


def trial(g, setting, radius, shape):
    name = f"{setting}/{radius}/{shape}/central/optical"
    saved = ARCHIVE["details"][name]
    (record,) = [
        q
        for q in DATA
        if q["parameters"]
        == dict(
            setting=setting,
            radius=radius,
            shape=shape,
            goal="central",
            initial="optical",
        )
    ]
    if record["id"] not in ARCHIVE["inputs"]:
        raise ValueError("unregistered calibration")
    z = record["theta_k2"]
    state = physical(z)
    np.testing.assert_allclose(state, saved["state"], atol=1.0e-12, rtol=0.0)
    data, best = p.calibration(g, setting, radius, shape)
    params = fits.variant(setting, shape)
    original, _, coef = residuals(data, params, z)
    if abs(original - best["chi2"] - saved["delta"]) > 1.0e-5:
        raise ArithmeticError("optical cost replay")

    def margin(h):
        d = r.c.survey_point(
            r.P, state[:2], [state[2], h], 1.0, 0.25, "spectrum", r.c.orbits.ECLIPSE
        )
        return -d["rate"] - p.C - 5.0e-6

    passed = saved["modes"]["passes"]["central"]
    h = state[3] if passed else shift(state[3], margin)
    out = dict(
        parent=record["id"],
        previous=passed,
        z=z,
        prior_delta=saved["delta"],
        prior_gap=saved["modes"]["gap"],
        repair=None,
    )
    if h is None:
        return out

    def changed(target):
        new = adjusted(z, target)
        pt = physical(new)
        if pt[:3] + pt[4:] != state[:3] + state[4:] or not MIN < pt[3] < MAX:
            raise ArithmeticError("more than one physical input changed")
        if not r.detail(pt, 0.5, "577")["optical"]:
            raise ArithmeticError("optical cuts")
        modes = e.evaluate(pt)
        fixed, res, _ = residuals(data, params, new, coef)
        refit, _, _ = residuals(data, params, new)
        if refit > fixed + 1.0e-6:
            raise ArithmeticError("linear projection")
        valid = modes["modes"]["passes"]["central"] is True
        return dict(
            state=pt,
            theta_k2=new,
            modes=modes["modes"],
            change=target - state[3],
            change_sigma=(target - state[3]) / 0.001,
            fixed_increment=fixed - original,
            refit_increment=refit - original,
            fixed_delta=fixed - best["chi2"],
            signed_sigma=res,
            equal=e.clocks(modes) if valid else None,
        )

    out["repair"] = changed(h)
    reverse = 2 * state[3] - h
    if not passed and MIN < reverse < MAX:
        out["opposite"] = changed(reverse)
    return out


def join():
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__ + ".test_radius")
    log = io.StringIO()
    run = unittest.TextTestRunner(stream=log).run(suite)
    if not run.wasSuccessful():
        raise ValueError(log.getvalue())
    rows, ids = collect("j0651-radius-trial", GRID, lambda q: q["sources"] == SOURCES)
    groups = {}
    for key, packet in rows.items():
        row = packet["row"]
        k = "/".join(map(str, key))
        a = row["repair"]
        opposite = row.get("opposite")
        item = dict(
            parent=row["parent"],
            prior=row["prior_delta"],
            prior_gap=row["prior_gap"],
            previously_passed=row["previous"],
            valid=bool(a and a["equal"]),
            opposite=bool(opposite and opposite["equal"]),
        )
        if a:
            item.update(
                {
                    t: a[t]
                    for t in (
                        "state",
                        "change",
                        "change_sigma",
                        "fixed_increment",
                        "refit_increment",
                        "fixed_delta",
                        "equal",
                    )
                }
            )
        groups[k] = item
    repaired = [v for v in groups.values() if not v["previously_passed"] and v["valid"]]
    if sum(v["previously_passed"] for v in groups.values()) != 1:
        raise ArithmeticError("original control")

    def span(field):
        x = [v[field] for v in repaired]
        return [min(x), max(x)] if x else None

    return dict(
        inputs=ids,
        sources=SOURCES,
        groups=groups,
        repaired=len(repaired),
        opposite=sum(v["opposite"] for v in groups.values()),
        tests=run.testsRun,
        ranges={
            k: span(k)
            for k in (
                "change",
                "change_sigma",
                "fixed_increment",
                "refit_increment",
                "fixed_delta",
            )
        },
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        par = dict(setting=sys.argv[1], radius=int(sys.argv[2]), shape=sys.argv[3])
        evidence(
            "reading", dict(parameters=par, sources=SOURCES, row=trial(model(), **par))
        )
    else:
        evidence("summary", join())
    verdict("diagnostic")
