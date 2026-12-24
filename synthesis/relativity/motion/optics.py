"""Fit only Gemini and the primary velocity. Keep orbital decay for the final join."""

from collections import defaultdict
from itertools import product
from functools import lru_cache
import sys
from pathlib import Path
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from ..parity import binary, review

# The old photometry code expects the ellc 1.9.1 flux API.
sys.path.insert(0, str(Path(__file__).parent / "vendor"))
try:
    from gravity.compact_binary.j0651.secondary.quadrature import geometry as g
finally:
    sys.path.pop(0)
DATA = binary.RESULTS.parent / "data/gemini-photometry.csv"
QUALITY = ("cut", "all")
MODES = {
    "roche": {},
    "free": {"extra": True},
    "dark": {"gdc": 0.25},
    "bright": {"gdc": 0.5},
    "fine": {"steps": 1024, "grid": "default"},
    "sequence": {},
    "ensemble": {},
}
MAIN = ("roche", "free")
BLOCKS = 12
SIZE = 32
APERTURES = (5, 7)


@lru_cache(None)
def cycles():
    return np.unique(g.Photometry(DATA).cycle)


def prepare(aperture, quality, fold, mode="roche"):
    z = g.Photometry(
        DATA,
        aperture,
        ensemble=mode == "ensemble",
        use_sequence=mode == "sequence",
        quality=quality == "cut",
    )
    # Define the split and common rows once with the nominal time convention.
    base = g.Photometry(DATA)
    if not np.array_equal(base.names, z.names):
        raise ValueError("Changed exposure order")
    pick = (base.cycle % 4 == fold) if fold < 4 else (base.cycle == cycles()[fold - 4])
    held = z.use & pick
    z.use &= ~pick
    z.cycle = base.cycle
    for j in range(len(z.groups)):
        group = z.block == j
        scale = np.median(z.y[group & z.use])
        z.y[group] /= scale
        z.initial_sd[group] /= scale
    return z, held, pick & base.use


def noise(fold, i, cycle):
    rng = np.random.default_rng([16122026, 370, fold, i])
    signs = rng.choice([-1.0, 1.0], size=len(cycles()))
    return signs[np.searchsorted(cycles(), cycle)], float(rng.normal())


def solution(fit):
    return dict(
        theta=fit["theta"], k2=fit["k2"], chi2=fit["chi2"], at_bound=fit["at_bound"]
    )


def estimate(z, mode, start=None):
    try:
        return g.fit(z, None, MODES[mode], start)
    except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
        return dict(unresolved=str(exc))


def train(aperture, quality, mode, fold):
    z, held, common = prepare(aperture, quality, fold, mode)
    z.calibrate_noise({})
    fit = estimate(z, mode)
    return z, held, common, fit


def fit(aperture, quality, mode, fold):
    z, held, common, y = train(aperture, quality, mode, fold)
    if "unresolved" in y:
        return y
    theta, k = np.array(y["theta"]), y["k2"]
    geometrical = z.design_matrix(theta, k, MODES[mode])
    native = geometrical @ y["coeff"] - z.y
    rows = {
        i: dict(
            frame=z.names[i],
            cycle=int(z.cycle[i]),
            common=bool(common[i]),
            native=float(native[i]),
            native_sigma=float(z.sd[i]),
        )
        for i in np.flatnonzero(held)
    }
    # Freeze all physical and timing parameters. Only detector linear coefficients
    # are recalibrated on the training rows of each target aperture.
    for a in APERTURES:
        target, _, mask = prepare(
            a, "cut", fold, mode="sequence" if mode == "sequence" else "roche"
        )
        if not np.array_equal(mask, common):
            raise ValueError("Changed common targets")
        target.calibrate_noise({})
        _, coef = target.evaluate(theta, k, MODES[mode])
        signed = target.design_matrix(theta, k, MODES[mode]) @ coef - target.y
        for i in np.flatnonzero(common):
            rows[i]["signed" + str(a)] = float(signed[i])
            rows[i]["square" + str(a)] = float((signed[i] / target.sd[i]) ** 2)
    return dict(
        training=int(sum(z.use)), solution=solution(y), rows=list(rows.values())
    )


def draw(aperture, quality, mode, fold, block):
    z, held, common, y = train(aperture, quality, mode, fold)
    if "unresolved" in y:
        return y
    mask = z.use
    baseline = z.y.copy()
    residual, _ = z.evaluate(np.asarray(y["theta"]), y["k2"], MODES[mode])
    scale = np.sqrt(y["data_points"] / y["dof"])
    results = []
    for i in range(SIZE):
        sign, normal = noise(fold, block * SIZE + i, z.cycle[mask])
        z.y[mask] = baseline[mask] + z.sd[mask] * residual * (sign * scale - 1)
        z.rv_centre = y["theta"][9] + z.rv_sd * normal
        u = estimate(z, mode, [*y["theta"], y["k2"]])
        results.append(u if "unresolved" in u else solution(u))
        report(i + 1, SIZE, "orbital-block resamples")
    return dict(base=solution(y), draws=results)


def derive(y):
    # Timing comparisons are retrospective and cannot change the measured flux predictions.
    return review.optical_fit(y, binary.survey())


def score(packets):
    unique = {}
    counts = defaultdict(int)
    speeds = []
    missing = []
    bounded = 0
    for idx, y in packets:
        if idx in unique:
            raise ValueError("Repeated draw")
        unique[idx] = 1
        if "unresolved" in y:
            missing.append(idx)
            continue
        z = derive(y)
        speeds.append(z["k2"])
        bounded += int(any(y["at_bound"]))
        if z["linked"]:
            counts["optical"] += 1
            if z["common_spin"] is not None:
                counts["shared"] += 1
            for key, rate in z["rates"].items():
                if rate["spin"] is not None:
                    counts[key] += 1
    return dict(
        n=len(unique),
        unresolved=missing,
        boundary=bounded,
        counts=dict(counts),
        velocity=(
            np.percentile(speeds, [2.5, 16, 50, 84, 97.5]).tolist() if speeds else None
        ),
    )


def combine(packets, bootstrap):
    if bootstrap:
        wanted = set(product(APERTURES, QUALITY, MAIN, range(4), range(BLOCKS)))
    else:
        wanted = set(product(APERTURES, QUALITY, MODES, range(4))) | set(
            product(APERTURES, QUALITY, MAIN, range(4, 40))
        )
    grouped = defaultdict(list)
    for p, f in packets:
        key = tuple(p[k] for k in ("aperture", "quality", "mode", "fold"))
        key = key + (p["block"],) if bootstrap else key
        if key not in wanted:
            raise ValueError("Unexpected observation settings")
        wanted.remove(key)
        y = f["optical.json"]
        if y["parameters"] != p:
            raise ValueError("Mixed settings")
        grouped[key[:3]].append((key[3:], y))
    if wanted:
        raise ValueError("Missing optical fits")
    summaries = {}
    comparisons = {}
    errors = {}
    for (a, q, m), group in sorted(grouped.items()):
        label = f"{a}/{q}/{m}"
        if bootstrap:
            summaries[label] = {}
            for fold in range(4):
                draws = []
                for (j, i), y in sorted(group):
                    if j != fold:
                        continue
                    rows = y.get("draws", [y] * SIZE)
                    if len(rows) != SIZE:
                        raise ValueError("Truncated bootstrap")
                    draws.extend((i * SIZE + t, v) for t, v in enumerate(rows))
                summaries[label][str(fold)] = score(draws)
        else:
            for tag in ("folds", "cycles"):
                block = [
                    (idx[0], y)
                    for idx, y in sorted(group)
                    if (idx[0] < 4) == (tag == "folds")
                ]
                if not block:
                    continue
                name = label + "/" + tag
                rows = [r for i, y in block for r in y.get("rows", []) if r["common"]]
                if len({r["frame"] for r in rows}) != len(rows):
                    raise ValueError("Repeated held exposure")
                totals = defaultdict(float)
                for r in rows:
                    totals[r["cycle"]] += (r["square5"] + r["square7"]) / 2
                if len(rows) == 690:
                    errors[name] = dict(totals)
                summaries[name] = dict(
                    n=len(rows),
                    squared=sum(totals.values()),
                    by_cycle=dict(totals),
                    fits={
                        i: derive(y["solution"]) if "solution" in y else y
                        for i, y in block
                    },
                )
    for k, t in errors.items():
        if not k.startswith("5/"):
            continue
        other = "7" + k[1:]
        if other not in errors:
            continue
        delta = np.array([errors[other][j] - t[j] for j in sorted(t)])
        comparisons[k[2:]] = dict(
            seven_minus_five=float(delta.sum()),
            seven_better=int(sum(delta < 0)),
            cycles=len(delta),
            scatter=float(delta.std(ddof=1) * np.sqrt(len(delta))),
            leave_one_out=[float(v) for v in (delta.sum() - delta)],
        )
    return dict(summaries=summaries, paired=comparisons)


def main(action, *args):
    if action in ("fit", "draw"):
        a, q, m, j, *rest = args
        p = dict(aperture=int(a), quality=q, mode=m, fold=int(j))
        if rest:
            p.update(block=int(rest[0]))
        y = (fit if action == "fit" else draw)(**p)
        evidence("optical", dict(y, parameters=p))
        verdict("gap" if "unresolved" in y else "diagnostic")
    elif action == "score":
        kind = args[0]
        packets, hashes = parents("motion-" + kind)
        out = combine(packets, kind == "draw")
        evidence("optics", dict(out, inputs=hashes))
        verdict("diagnostic")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
