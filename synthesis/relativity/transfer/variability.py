"""A common random brightness pattern for all baselines within one integration."""

from itertools import product, combinations_with_replacement
from functools import lru_cache
import sys
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from ..motion import radio as m

r, t = m.r, m.t
OPTIONS = ("round", "fixed", "balanced", "switch", "active8", "active16", "full16")
TRIALS = (("active8", 0.7, 8), ("active16", 0.7, 16), ("full16", 1.0, 16))


def triples(z, idx):
    a, b, c = idx
    return z[:, a] * z[:, b] * z[:, c].conj()


def panel(y, cal):
    tri = {key: idx for key, idx in m.c.triangles(y).items() if m.c.separate(key)}
    times = np.unique(y.time)
    mask = np.zeros((len(times), len(tri)), bool)
    obs = np.zeros(mask.shape, complex)
    rows = []
    for j, idx in enumerate(tri.values()):
        i = np.searchsorted(times, y.time[idx[0]])
        mask[i, j] = True
        obs[i, j] = m.c.product(y.z, idx)
        rows.append((j, i, idx))
    cov, _ = m.transfer(cal, list(tri), "day")
    groups = []
    unique, group = np.unique(mask, axis=0, return_inverse=True)
    for i, pat in enumerate(unique):
        if not pat.any():
            continue
        cols = np.flatnonzero(pat)
        groups.append(
            (
                np.flatnonzero(group.reshape(-1) == i),
                cols,
                np.linalg.inv(cov[np.ix_(cols, cols)]),
            )
        )
    return rows, groups, obs, int(mask.sum())


def quadratic(grid, z):
    rows, groups, obs, n = grid
    pred = np.zeros((len(z), *obs.shape), complex)
    for j, i, idx in rows:
        pred[:, i, j] = triples(z, idx)
    e = pred - obs
    gram = np.zeros((len(z), len(z)))
    for i, cols, inv in groups:
        a = e[:, i[:, None], cols]
        flat = a.reshape(len(z), -1)
        gram += ((a.conj() @ inv).reshape(flat.shape) @ flat.T).real
    return (gram + gram.T) / (2 * n)


def weights(mass, sign):
    mass = np.asarray(mass)
    return np.r_[1 - mass.sum(), (mass + sign) / 2, (mass - sign) / 2]


def fit_signs(gram, mass):
    # Enumerate every face of the signed-weight box, including its interior.
    w = weights(mass, np.zeros(4))
    j = np.flatnonzero(mass)
    if not len(j):
        return w
    basis = np.vstack([np.zeros((1, 4)), np.eye(4) / 2, -np.eye(4) / 2])[:, j]
    bounds = mass[j]
    h = basis.T @ gram @ basis
    g = basis.T @ gram @ w
    best = float(w @ gram @ w)
    solution = w
    for status in product((-1, 0, 1), repeat=len(j)):
        x = np.array(status) * bounds
        free = np.flatnonzero(np.asarray(status) == 0)
        if len(free):
            x[free] = np.linalg.lstsq(
                h[np.ix_(free, free)], -(g + h @ x)[free], rcond=1e-12
            )[0]
            if np.any(abs(x) > bounds + 1e-10):
                continue
        candidate = w + basis @ np.clip(x, -bounds, bounds)
        loss = candidate @ gram @ candidate
        if loss < best:
            best = loss
            solution = candidate
    return solution


@lru_cache(None)
def candidates(n):
    groups = {}
    for cuts in combinations_with_replacement(range(n + 1), 4):
        counts = np.diff((0, *cuts))
        key = (cuts[3], counts[0] - counts[2], counts[1] - counts[3])
        groups.setdefault(key, []).append(counts / n)
    return np.stack([g[0] for g in groups.values()]), list(groups.values())


def images(design, h, amplitude):
    a, b, angles = design
    axis = b[h] * angles[9:13] / 0.7
    z = a[h] - 1j * amplitude * axis
    return np.vstack((a[h], z, z.conj()))


def fit_power(y, design):
    a, b, angles = design
    out = {}
    for h in range(len(r.PROFILES)):
        zero = y.mean(a[h] ** 2)
        term = y.mean((b[h] * angles[9:13] / 0.7) ** 2)
        for k, amp, n in TRIALS:
            mass, _ = candidates(n)
            value = t.loss(zero + (mass * amp**2) @ term, y.observed).mean(axis=-1)
            i = int(value.argmin())
            if k not in out or value[i] < out[k][0]:
                out[k] = (float(value[i]), h, i)
    return out


def train(y, design, cal):
    grid = panel(y, cal)
    result = {}

    def add(name, h, amp, w, g):
        if min(w) < -1.0e-12 or abs(sum(w) - 1) > 1.0e-12:
            raise ArithmeticError("invalid probabilities")
        result[name] = dict(
            profile=int(h), amp=amp, weights=w.tolist(), training=float(w @ g @ w)
        )

    chosen = m.c.train(design, y)
    symmetric = t.choose(y, design, y.observed)["round"]
    h = symmetric["profile"]
    add("round", h, 0.0, np.eye(9)[0], quadratic(grid, images(design, h, 0.0)))
    h = chosen["profile"]
    amp, angle = chosen["modulation"]
    g = quadratic(grid, images(design, h, amp))
    axis = int(angle // 45) % 4
    mass = np.eye(4)[axis]
    s = 1 if g[axis + 1, axis + 1] <= g[axis + 5, axis + 5] else -1
    add("fixed", h, amp, weights(mass, mass * s), g)
    add("balanced", h, amp, weights(mass, np.zeros(4)), g)
    add("switch", h, amp, fit_signs(g, mass), g)
    best = fit_power(y, design)
    for k, amp, n in TRIALS:
        loss, h, i = best[k]
        g = quadratic(grid, images(design, h, amp))
        _, groups = candidates(n)
        w = min((fit_signs(g, mass) for mass in groups[i]), key=lambda w: w @ g @ w)
        add(k, h, amp, w, g)
        result[k].update(power=loss, equivalent=len(groups[i]))
    return result


def score(y, design, cal, models):
    grid = panel(y, cal)
    out = {}
    cache = {}
    for key, s in models.items():
        h, amp = s["profile"], s["amp"]
        w = np.array(s["weights"])
        if (h, amp) not in cache:
            z = images(design, h, amp)
            cache[h, amp] = quadratic(grid, z), y.mean(abs(z) ** 2), z
        g, p, z = cache[h, amp]
        power = w @ p
        # Coherent static image with identical mean brightness, scored separately.
        mean = w @ z
        q = float(w @ g @ w)
        out[key] = dict(
            closure=q,
            power=float(t.loss(power, y.observed).mean()),
            coherent_closure=float(quadratic(grid, mean[None, :])[0, 0]),
            coherent_power=float(t.loss(y.mean(abs(mean) ** 2), y.observed).mean()),
            excess=float((power - y.mean(abs(mean) ** 2)).mean()),
            samples=grid[-1],
        )
    return out


def forecast(law, case, n, offset, screen):
    theta = t.stellar(law, case)["theta"] * (1 + offset / 1000)
    lib = t.basis(law, n)

    def design(y):
        return t.design(y, theta, screen / 100, lib)

    y = r.archive(r.TRAIN)
    cal = m.calibration(y)
    chosen = train(y, design(y), cal)
    tables = {}
    for i, k in enumerate([r.TRAIN, *m.DAYS]):
        y = r.archive(k)
        tables[k] = score(y, design(y), cal, chosen)
        report(i + 1, 5, "simultaneous tables")
    for key, val in chosen.items():
        check = tables[r.TRAIN][key]
        if abs(check["closure"] - val["training"]) > 1e-8:
            raise ArithmeticError("changed calibration")
        if "power" in val and abs(check["power"] - val["power"]) > 1e-9:
            raise ArithmeticError("changed mixture")
    return dict(
        parameters=dict(law=law, case=case, n=n, offset=offset, screen=screen),
        theta=theta,
        chosen=chosen,
        tables=tables,
    )


def reduce(packets):
    fields = ("law", "case", "n", "offset", "screen")
    expected = {
        f
        for l, k in product(m.LAWS, m.c.joint.CASES)
        for f in product([l], [k], m.c.LEVELS, m.c.offsets(k), t.SCREENS)
    }
    results = {}
    for p, f in packets:
        a = f["variability.json"]
        key = tuple(p[k] for k in fields)
        if p != a["parameters"]:
            raise ValueError("settings")
        expected.remove(key)
        results[key] = a
    if expected:
        raise ValueError("incomplete")
    paired = []
    for key, a in sorted(results.items()):
        z = dict(a["parameters"], tables={})
        for day, x in a["tables"].items():
            ref = results[("gr", *key[1:])]["tables"][day]
            if len({v["samples"] for v in x.values()}) != 1:
                raise ValueError("different coverage")
            z["tables"][day] = {
                h: [
                    y["closure"],
                    y["power"],
                    y["coherent_closure"],
                    y["coherent_power"],
                    y["closure"] - ref[h]["closure"],
                    y["power"] - ref[h]["power"],
                ]
                for h, y in x.items()
            }
        paired.append(z)
    return dict(
        nominal={l: results[(l, "primary", *t.NOMINAL)] for l in m.LAWS},
        paired=paired,
        columns=[
            "closure",
            "power",
            "coherent_closure",
            "coherent_power",
            "closure_minus_gr",
            "power_minus_gr",
        ],
    )


def main(action, *args):
    if action == "forecast":
        evidence("variability", forecast(*args[:2], *map(int, args[2:])))
    elif action == "score":
        packets, hashes = parents("transfer-variability")
        evidence("comparison", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
