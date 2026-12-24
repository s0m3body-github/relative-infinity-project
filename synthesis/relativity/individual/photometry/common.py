"""Frozen Gemini photometry and a read-only, hash-checked ellc flux runtime."""
import ctypes
import importlib.util
import sys
from pathlib import Path

import numpy as np
from rip_queue.data import sha

HERE = Path(__file__).parent
OBS = Path("gravity/compact_binary/j0651/secondary/quadrature")
DATA = OBS / "data/gemini-photometry.csv"
RESULTS = OBS / "results"
RUNTIME = Path("/opt/rip-queue/envs/ellc-1.9.1-2003e4ba591b")
SOURCES = {str(p): sha(p) for p in (HERE/"common.py", HERE/"protocol.md",
           HERE/"runtime.sha256", DATA, OBS/"geometry.py", OBS/"holdout.py",
           OBS.parent/"orbit.py", RESULTS/"cycle-predictions.csv", RESULTS/"held-cycles.json",
           RESULTS/"roche-geometry.json", RESULTS/"wide-geometry.json")}


def model():
    for line in (HERE/"runtime.sha256").read_text().splitlines():
        digest, name = line.split()
        if sha(RUNTIME/name) != digest:
            raise RuntimeError(f"unverified {name}")
    # fluxes.py is the unmodified wrapper from the archived source distribution.
    # Load the same Fortran runtime on hosts with and without a system installation.
    ctypes.CDLL(str(RUNTIME/"libgfortran.so.5"))
    spec = importlib.util.spec_from_file_location("ellc", RUNTIME/"fluxes.py")
    ellc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ellc)
    sys.modules["ellc"] = ellc
    from gravity.compact_binary.j0651.secondary.quadrature import geometry
    return geometry


def partition(base, fold, inclusive=False):
    valid = np.ones_like(base.use) if inclusive else base.use
    test = valid & (base.cycle % 4 == fold)
    train = valid & ~test
    if (len(base.names) != 691 or base.use.sum() != 690
            or len(set(base.names)) != 691 or len(set(base.cycle[base.use])) != 36
            or set(base.cycle[test]) & set(base.cycle[train])
            or (not inclusive and fold == 0 and test.sum() != 157)):
        raise ValueError("exposure membership")
    return train, test


def paired(delta, cycle, night):
    """Descriptive resampling of paired held losses, conditional on the fitted curves."""
    if not np.all(np.isfinite(delta)):
        raise ArithmeticError("nonfinite held loss")
    rng = np.random.default_rng(221226)
    draws = np.zeros(10000)
    totals, by_night = {}, {}
    for n in np.unique(night):
        ids = np.unique(cycle[night == n])
        values = np.array([delta[cycle == c].sum() for c in ids])
        if set(ids) & set(totals):
            raise ValueError("cycle shared across nights")
        totals.update(zip(ids.tolist(), values.tolist()))
        by_night[str(n)] = float(values.sum())
        draws += rng.choice(values, (len(draws), len(ids))).sum(axis=1)
    return dict(total=float(delta.sum()), by_night=by_night,
                delete_night={n: float(delta.sum()-s) for n,s in by_night.items()},
                quantiles=np.quantile(draws,[.025,.975]).tolist(), by_cycle=totals)
