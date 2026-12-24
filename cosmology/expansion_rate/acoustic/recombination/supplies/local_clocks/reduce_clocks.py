"""Estimate a drift and perihelion response with the covariance of the clock evaluations."""

import argparse
import csv
import json
from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

from .inputs import write_csv

BASE = Path(__file__).parent
REFERENCE = 58484.0  # 2019 Jan 1, just a time origin
YEAR = 365.25
PERI = 0.9832842683943220
APH = 1.016696059375904


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def gls(y, X, C):
    L = np.linalg.cholesky(C)
    Z = solve_triangular(L, X, lower=True)
    u, s, vt = np.linalg.svd(Z, full_matrices=False)
    keep = s > s[0] * max(Z.shape) * np.finfo(float).eps
    G = (vt[keep].T / s[keep]) @ u[:, keep].T
    weights = solve_triangular(L.T, G.T, lower=False).T
    if not np.allclose((weights @ X)[:2], np.eye(X.shape[1])[:2], atol=1e-8):
        raise ValueError(
            "The retained clocks do not identify the slope and seasonal amplitude."
        )
    coeff = weights @ y
    residual = y - X @ coeff
    white = solve_triangular(L, residual, lower=True)
    V = G @ G.T
    return (
        coeff[:2],
        V[:2, :2],
        weights[:2],
        residual,
        float(white @ white),
        int(keep.sum()),
    )


def indicators(labels):
    return np.array(
        [[v == cat for cat in sorted(set(labels))] for v in labels], dtype=float
    )


def lab(name):
    if name.startswith("NIM"):
        return "NIM"
    return name.split("-")[0]


def evaluation_covariance(rows, *, rho_b=1.0, link="endpoints", jump=0, cited_b=False):
    def col(k):
        return np.array([float(r[k]) for r in rows])

    clocks = [r["clock"] for r in rows]
    windows = [(r["start"], r["end"]) for r in rows]
    ua, ub = col("type_a"), col("type_b")
    ulink = np.minimum(col("link"), ua)
    C = np.diag(ua**2 + (1 - rho_b) * ub**2 + 1 / 12)
    b_groups = clocks
    if cited_b:
        b_groups = [
            (
                r["code"],
                r["reference_year"],
                r["systematic_ref"],
                "" if r["systematic_ref"].startswith("T") else r["issue"],
            )
            for r in rows
        ]
    B = indicators(b_groups) * ub[:, None]
    C += rho_b * B @ B.T
    if jump:
        # Each optical instrument can acquire an independent, permanent offset
        # at a reference change. A single observed era already has a free zero.
        changes = []
        for c in sorted(set(clocks)):
            eras = sorted({r["reference_year"] for r in rows if r["clock"] == c})
            for era in eras[1:]:
                changes.append(
                    [r["clock"] == c and r["reference_year"] >= era for r in rows]
                )
        J = np.array(changes, dtype=float) * jump
        C += J.T @ J
    if link != "independent":
        # The same timing link can be used by several clocks. A time error
        # shared between endpoints of adjacent frequency estimates changes sign.
        if link == "endpoints":
            tags = sorted(
                {(lab(r["clock"]), r[k]) for r in rows for k in ("start", "end")}
            )
            M = np.zeros((len(rows), len(tags)))
            for i, r in enumerate(rows):
                for sign, k in ((-1, "start"), (1, "end")):
                    M[i, tags.index((lab(r["clock"]), r[k]))] = (
                        sign * ulink[i] / np.sqrt(2)
                    )
        elif link == "same window":
            M = (
                indicators([(lab(c), w) for c, w in zip(clocks, windows, strict=True)])
                * ulink[:, None]
            )
        else:
            raise ValueError(link)
        C += M @ M.T - np.diag(ulink**2)
    return C


def fit_network(
    raw,
    orbit,
    *,
    omit="",
    species="",
    epochs=False,
    rho_b=1.0,
    link="endpoints",
    correct=True,
    use_eal=False,
    jump=0,
):
    selected = defaultdict(list)
    for i, r in enumerate(raw):
        if lab(r["clock"]) == omit or (
            species and int(r["optical"]) and species not in r["clock"]
        ):
            continue
        selected[r["start"], r["end"]].append((i, r))
    data = [
        v
        for items in selected.values()
        if {r["optical"] for _, r in items} == {"0", "1"}
        for v in items
    ]
    ids = [i for i, _ in data]
    rows = [r for _, r in data]

    def col(k):
        return np.array([float(r[k]) for r in rows])

    opt = col("optical")
    mid = (col("start") + col("end")) / 2
    shape = np.array([orbit[r["start"], r["end"]] for r in rows])
    windows = [(r["start"], r["end"]) for r in rows]
    clocks = [r["clock"] for r in rows]
    offsets = [
        (c, r["reference_year"] if epochs else "")
        for c, r in zip(clocks, rows, strict=True)
    ]
    y = -col("eal_minus_clock") if use_eal else col("clock_minus_tt")
    if correct:
        y -= col("reference_offset")
    X = np.column_stack(
        [
            opt * (mid - REFERENCE) / YEAR,
            opt * shape,
            indicators(windows),
            indicators(offsets)[:, 1:],
        ]
    )
    C = evaluation_covariance(rows, rho_b=rho_b, link=link, jump=jump)
    beta, V, W, resid, chisq, rank = gls(y, X, C)
    # Calendar-year cluster sandwich is a sensitivity to temporal correlations.
    years = np.array([(date(1858, 11, 17) + timedelta(days=int(m))).year for m in mid])
    groups = sorted(set(years))
    shifts = np.array([W[:, years == yr] @ resid[years == yr] for yr in groups])
    robust = shifts.T @ shifts * len(groups) / (len(groups) - 1)
    result = {
        "drift": beta[0],
        "annual": beta[1],
        "cov": V.tolist(),
        "errors": np.sqrt(V.diagonal()).tolist(),
        "cluster_errors": np.sqrt(robust.diagonal()).tolist(),
        "chi2": chisq,
        "dof": len(y) - rank,
        "windows": len(set(windows)),
        "endpoints": len(rows),
        "instruments": len(set(clocks)),
        "first": min(col("start")),
        "last": max(col("end")),
    }
    return result, [(i, float(v), float(u)) for i, v, u in zip(ids, *W, strict=True)]


def fit_ptb(rows, orbit):
    mjd = np.array([float(r["mjd"]) for r in rows])
    yr = (mjd - REFERENCE) / YEAR
    ephem = np.array([orbit[r["mjd"], r["mjd"]] for r in rows])
    # The paper reports the fitted fractional amplitude with a fixed perihelion cosine.
    harmonic = np.cos(2 * np.pi * (mjd - 58121.23264) / 365.260)
    factor = 1e17 / 429228004229873.0
    y = np.array([(float(r["published_offset_Hz"]) - 873) * factor for r in rows])

    def col(k):
        return np.array([float(r[k]) for r in rows])

    def projected(X, C):
        L = np.linalg.cholesky(C)
        fp = solve_triangular(L, X, lower=True)
        M = np.linalg.inv(fp.T @ fp)
        G = solve_triangular(L.T, fp @ M, lower=False).T
        beta = G @ y
        res = solve_triangular(L, y - X @ beta, lower=True)
        return {
            "coefficients": beta.tolist(),
            "covariance": M.tolist(),
            "chi2": float(res @ res),
            "dof": len(y) - len(beta),
        }

    ind = indicators([r["fountain"] for r in rows])
    same_date = indicators(list(mjd))
    cosine_design = np.column_stack([harmonic, np.ones(len(y))])
    quoted = col("total_Hz") * factor
    published = projected(cosine_design, np.diag(quoted**2))
    weights = (
        np.linalg.solve(
            (cosine_design.T / quoted**2) @ cosine_design, cosine_design.T / quoted**2
        )
    )[0]
    published["drift_leakage_years"] = float(weights @ yr)
    published["orbit_projection"] = float(weights @ ephem)
    published["max_center_rounding_1e17"] = float(
        np.abs(weights).sum() * 0.005 * factor
    )
    ua = col("cs_type_a") * 10
    ext = same_date * (col("extrapolation") * 10)[:, None]
    clock = ind * (col("cs_type_b") * 10)[:, None]
    sr = col("sr_type_b") * 10
    C = (
        np.diag(ua**2 + (factor * 0.01) ** 2 / 12)
        + ext @ ext.T
        + clock @ clock.T
        + np.outer(sr, sr)
    )
    joint = projected(np.column_stack([yr, ephem, ind]), C)
    return {
        "printed_table_fit": published,
        "joint": joint,
        "readings": len(rows),
        "dates": len(set(mjd)),
    }


def run(folder, out):
    raw = read(folder / "bipm-windows.csv")
    half = (1 / PERI - 1 / APH) / 2
    mean = (1 / PERI + 1 / APH) / 2
    orbit = {
        (r["start"], r["end"]): (float(r["mean_inverse_au"]) - mean) / half
        for r in read(folder / "orbit.csv")
    }
    main, weights = fit_network(raw, orbit)
    fit = {}
    configs = {
        "independent links": {"link": "independent"},
        "same-window links": {"link": "same window"},
        "uncorrelated B": {"rho_b": 0.0},
        "half-correlated B": {"rho_b": 0.5},
        "instrument and reference era": {"epochs": True},
        "unadjusted reference": {"correct": False},
        "EAL contrast": {"use_eal": True},
        "strontium": {"species": "Sr"},
        "ytterbium": {"species": "Yb"},
    }
    configs.update(
        {f"omit {v}": {"omit": v} for v in sorted({lab(r["clock"]) for r in raw})}
    )
    for label, kwargs in configs.items():
        fit[label] = fit_network(raw, orbit, **kwargs)[0]
    # Sensitivity to an additional jump at each frequency-reference revision.
    # This boundary is calculated after the primary score, for the archived
    # negative witness only. It has no role in estimating the field phase.
    from .material import clock_rate

    negative = json.loads((BASE / "boundaries.json").read_text())["red negative"]
    target = clock_rate(16, negative["x"], negative["velocity_per_year"], 1.0)

    def distance(jump):
        f, _ = fit_network(raw, orbit, jump=jump)
        return abs(f["drift"] - 1e17 * target) / f["errors"][0]

    lo, hi = 0.0, 1000.0
    if not distance(lo) > 1.96 > distance(hi):
        raise ValueError("Sensitivity crossing is unbracketed")
    for _ in range(23):
        mid = (lo + hi) / 2
        if distance(mid) > 1.96:
            lo = mid
        else:
            hi = mid
    offsets = {"crossing_interval": [lo, hi], "grid": {}}
    for size in (1, 5, 10, 20, 50, 100):
        f, _ = fit_network(raw, orbit, jump=size)
        offsets["grid"][size] = [f["drift"], f["errors"][0], distance(size)]
    ptb = fit_ptb(read(folder / "ptb-strontium.csv"), orbit)
    out.write_text(
        json.dumps(
            {"bipm": main, "checks": fit, "reference_jump": offsets, "ptb": ptb},
            allow_nan=False,
            indent=2,
        )
        + "\n"
    )
    write_csv(
        out.with_name("weights.csv"),
        [
            {
                "start": raw[i]["start"],
                "end": raw[i]["end"],
                "code": raw[i]["code"],
                "drift_weight": a,
                "annual_weight": b,
            }
            for i, a, b in weights
        ],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    run(a.folder, a.output)
