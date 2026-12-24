"""Rotational sensitivity on the archived Keck ESI magnesium pixels."""

import csv
import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from gravity.compact_binary.j0651 import records as eclipses
from gravity.compact_binary.j0651.secondary.quadrature import metals as m
from rip_queue.data import sha
from rip_queue.science import dataset, evidence, verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
OBS = Path(m.__file__).parent
META = OBS.parent / "results"
RECORD = OBS / "results/magnesium.json"
ARCHIVE = json.loads(RECORD.read_bytes())
STATES = json.loads((HERE / "replay.json").read_bytes())["details"]
LIMIT = json.loads((HERE / "cover.json").read_bytes())["levels"]["64"]["lag"][
    "split_secondary"
]["2"]["immediate"]
FRACTION = m.F
SETTINGS = {
    "nominal": {},
    "wide": dict(aperture="wide"),
    "curved": dict(degree=2),
    "broad": dict(intrinsic=100),
    "closer_quadrature": dict(cut=0.92),
    "lower_aperture": dict(prefix="comparison"),
}
GRID = dict(setting=list(SETTINGS), line=["MgII", "MgI"], aperture=[5, 7], order=[24, 48])
OMEGA = 2 * np.pi / m.spectra.P
MAX_ROTATION = OMEGA * 695700 * 0.0162
LAG = 0.0578
SOURCES = {
    p.name: sha(p)
    for p in (
        HERE / "rotation.py", HERE / "rotation.md", HERE / "test_rotation.py",
        HERE / "replay.json", HERE / "cover.json", RECORD, OBS / "metals.py",
        OBS / "diagnostics.py", OBS.parent / "spectra.py", OBS.parent / "orbit.py",
        META / "esi-exposures.csv", META / "comparison-exposures.csv",
        Path("rip_queue/datasets/j0651-keck.sha256"),
    )
}


def disk(n):
    angle = np.arange(1, n + 1) * np.pi / (n + 1)
    return np.cos(angle), 2 * np.sin(angle)**2 / (n + 1)


def orbit(aperture):
    row = STATES[f"nominal/{aperture}/free_modulation/overlap/optical"]
    if not row["modes"]["passes"]["overlap"]:
        raise ArithmeticError("lost timing witness")
    m1, m2, _, r2, inc = row["state"]
    sini = np.sin(np.deg2rad(inc))
    speed = m.C_KMS * sini * (OMEGA * eclipses.T_SUN * (m1 + m2))**(1/3)
    return float(speed * m1 / (m1 + m2)), float(OMEGA * 695700 * r2 * sini)


def derivative(sigma):
    return 1 / (2 * np.pi**0.25 * sigma**1.5)


def bound(pix, area):
    widths = pix.high - pix.low
    if np.min(widths) <= 0 or np.any(pix.high[:, :-1] > pix.low[:, 1:]):
        raise ValueError("invalid pixel partition")
    scale = np.max(np.abs(pix.weight * pix.cont) / np.sqrt(widths), axis=1)
    shift = 0.5 * MAX_ROTATION * max(pix.lines) / m.C_KMS
    return float(area * shift * np.linalg.norm(scale * derivative(pix.sigma[:, 0])))


def contrast(fast, slow, data):
    d = fast - slow
    d2 = float(d @ d)
    zero = float(slow @ slow - fast @ fast)
    a, b = 2 * float(fast @ d), 2 * float(slow @ d)
    if max(abs(zero + a - d2), abs(zero + b + d2)) > 1e-11:
        raise ArithmeticError("injection sign")
    delta = zero + 2 * float(data @ d)
    return dict(distance=d2**0.5, delta_chi2=delta, inject_fast=delta+a, inject_slow=delta+b)


def score(pix, k, v, order, original):
    nuisance = np.stack([pix.signal(0., 0.), pix.signal(-616.9, -7.7)], axis=-1)
    basis = np.linalg.qr(nuisance.reshape(-1, 2), mode="reduced")[0]

    def project(z):
        vec = z.ravel()
        return vec - basis @ (basis.T @ vec)

    real = project(pix.obs)
    ew = float(pix.black_equivalent_width())
    rival = [ew * project(pix.signal(speed, 12.3)) for speed in m.RIVALS]
    control = contrast(rival[0], rival[1], real)
    if len(pix.sine) != original["exposures"] or not np.allclose(
        [ew, control["distance"], control["delta_chi2"]],
        [original["max_adopted_EW_A"], original["max_line_rival_distance"],
         original["rival_delta_chi2"]], rtol=2e-8, atol=1e-9
    ):
        raise ArithmeticError(("archived pixels", control, original))

    def rotating(speed):
        shape = sum(w * pix.signal(k, 12.3 + speed*x) for x, w in zip(*disk(order)))
        return ew * project(shape)

    fast = rotating(v)
    slow = rotating(v * (1 - LAG))
    off = ew * project(pix.signal(k, 12.3))
    full = bound(pix, ew)
    rows = dict(lag=contrast(fast, slow, real), rest=contrast(fast, off, real))
    for label, factor in (("lag", LAG), ("rest", 1.0)):
        rows[label]["upper"] = full * factor
        if rows[label]["distance"] > full * factor + 1e-12:
            raise ArithmeticError("rotation envelope")
    return dict(exposures=len(pix.sine), ew=ew, control=control, **rows)


def trial(setting, line, aperture, order):
    options = SETTINGS[setting]
    prefix = options.get("prefix", "esi")
    with (META / (prefix + "-exposures.csv")).open() as f:
        meta = list(csv.DictReader(f))
    bjd = np.array([float(row["mid_bjd_tdb"]) for row in meta])
    sine = np.sin(2 * np.pi * m.spectra.phase(bjd))
    nights = np.array([r["koaid"][3:11] for r in meta])
    k, v = orbit(aperture)
    archive = ARCHIVE["runs"][setting][line]["nights"]
    found = {}
    path = dataset("j0651-keck") / "build/j0651-secondary" / (prefix + ".npz")
    with np.load(path) as data:
        for night in np.unique(nights):
            mask = (nights == night) & (abs(sine) >= options.get("cut", 0.80))
            pix = m.Pixels(data, meta, mask, line, options.get("intrinsic", 25),
                           options.get("degree", 1), options.get("aperture", "default"))
            found[str(night)] = score(pix, k, v, order, archive[night])
    if set(found) != set(archive):
        raise ValueError("missing ESI night")
    return dict(k=k, vsini=v, difference=v*LAG, nights=found)


def join():
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__ + ".test_rotation")
    log = io.StringIO()
    run = unittest.TextTestRunner(stream=log).run(suite)
    if not run.wasSuccessful():
        raise ValueError(log.getvalue())
    rows, ids = collect("j0651-rotation-trial", GRID, lambda q: q["sources"] == SOURCES)
    groups, combined = {}, {}
    convergence = 0.
    for (setting, line, ap, order), packet in rows.items():
        if order != 48:
            continue
        row = packet["row"]
        groups[f"{setting}/{line}/{ap}"] = row
        other = rows[setting, line, ap, 24]["row"]
        entry = combined.setdefault(f"{setting}/{ap}", {})
        for night, result in row["nights"].items():
            for kind in ("lag", "rest"):
                total = entry.setdefault(kind, dict(distance=0., upper=0., delta_chi2=0.))
                for field, value in result[kind].items():
                    original = other["nights"][night][kind][field]
                    convergence = max(convergence, abs(value - original))
                for field in ("distance", "upper"):
                    total[field] = float(np.hypot(total[field], result[kind][field]))
                total["delta_chi2"] += result[kind]["delta_chi2"]
    return dict(groups=groups, combined=combined, lag=LAG, max_refinement=convergence,
                tests=run.testsRun, inputs=ids, sources=SOURCES)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        par = dict(setting=sys.argv[1], line=sys.argv[2], aperture=int(sys.argv[3]),
                   order=int(sys.argv[4]))
        evidence("reading", dict(parameters=par, row=trial(**par), sources=SOURCES))
    else:
        evidence("summary", join())
    verdict("diagnostic")
