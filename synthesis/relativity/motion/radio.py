"""An April 6 observer calibration shared across the four static radio forecasts."""

import sys
from itertools import combinations, product
import numpy as np
from ..parity import closure as c
from rip_queue.progress import report
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

r, t = c.r, c.t
LAWS = (*c.LAWS, "alternating")
DAYS = tuple(k for k in r.INDEX if k.startswith("097-"))
METRICS = ("raw", "phase", "day", "opposite", "within", "diagonal", "seen")


def array(y, z):
    tri = {key: idx for key, idx in c.triangles(y).items() if c.separate(key)}
    times = np.unique(y.time)
    mask = np.zeros((len(times), len(tri)), bool)
    obs = np.zeros(mask.shape, complex)
    pred = np.zeros_like(obs)
    for j, idx in enumerate(tri.values()):
        i = np.searchsorted(times, y.time[idx[0]])
        mask[i, j] = True
        obs[i, j] = c.product(y.z, idx)
        if z is not None:
            pred[i, j] = c.product(z, idx)
    return list(tri), mask, obs, pred, (12 * times).astype(int)


def calibration(y):
    keys, mask, obs, _, bins = array(y, None)

    def matrix(groups):
        # Centre within each time group. Embed absent observations as zero
        # centred fluctuations, normalized separately by the available counts.
        e = np.zeros_like(obs)
        dof = np.zeros(len(keys), int)
        for group in np.unique(groups):
            idx = groups == group
            m = mask[idx]
            count = m.sum(axis=0)
            mean = obs[idx].sum(axis=0) / np.maximum(count, 1)
            e[idx] = (obs[idx] - mean) * m
            dof += np.maximum(0, count - 1)
        if min(dof) <= 0:
            raise ValueError("unobserved training variance")
        e /= np.sqrt(dof)
        cov = e.T @ e.conj()
        # Fixed 50% diagonal shrinkage protects against near duplicates.
        return (cov + np.diag(cov.diagonal().real)) / 2

    return dict(keys=keys, day=matrix(bins * 0), within=matrix(bins))


def transfer(cal, keys, kind):
    mat = cal[kind]
    src = {k: i for i, k in enumerate(cal["keys"])}
    seen = [i for i, k in enumerate(keys) if k in src]
    training = [src[keys[i]] for i in seen]
    out = np.eye(len(keys), dtype=complex) * np.median(mat.diagonal().real)
    out[np.ix_(seen, seen)] = mat[np.ix_(training, training)]
    return out, seen


def score(y, z, cal, full):
    keys, mask, obs, pred, bins = array(y, z)
    day, seen = transfer(cal, keys, "day")
    shorter, _ = transfer(cal, keys, "within")
    residual = pred - obs
    opposite = pred.conj() - obs
    unique, group = np.unique(mask, axis=0, return_inverse=True)
    groups = [
        (row, np.flatnonzero(group.reshape(-1) == i))
        for i, row in enumerate(unique)
        if row.any()
    ]

    def cost(mat, eligible, both=False):
        loss = np.zeros(len(bins))
        rev = 0.0
        for pattern, rows in groups:
            idx = np.flatnonzero(pattern & eligible)
            if not len(idx):
                continue
            inv = np.linalg.inv(mat[np.ix_(idx, idx)])

            def square(err):
                e = err[np.ix_(rows, idx)]
                return ((e.conj() @ inv) * e).real.sum(axis=1)

            loss[rows] = square(residual)
            if both:
                rev += square(opposite).sum()
        return loss, float(rev)

    all_keys = np.ones(len(keys), bool)
    fixed = np.isin(np.arange(len(keys)), seen)
    total = mask.sum()
    known = int(mask[:, fixed].sum())
    q, rev = cost(day, all_keys, True)
    var = day.diagonal().real
    amp = np.abs(pred) * np.abs(obs)
    phase = 1 - np.divide(
        (pred * obs.conj()).real, amp, out=np.zeros_like(amp), where=amp > 0
    )
    out = dict(
        n=int(total),
        new=int(total - known),
        raw=float(np.sum(abs(residual) ** 2) / total),
        day=float(q.sum() / total),
        opposite=float(rev / total),
        phase=float(phase[mask].mean()),
        diagonal=float((abs(residual) ** 2 / var).sum() / total),
        within=float(cost(shorter, all_keys)[0].sum() / total),
        seen=float(cost(day, fixed)[0].sum() / known),
    )
    if full:
        out["bins"] = {str(v): float(q[bins == v].sum()) for v in np.unique(bins)}
        out["omit"] = {}
        for edge in sorted({p for k in keys for p in combinations(k, 2)}):
            keep = np.array([not set(edge) <= set(k) for k in keys])
            n = int(mask[:, keep].sum())
            out["omit"]["-".join(edge)] = dict(
                n=n,
                day=float(cost(day, keep)[0].sum() / n),
                raw=float(np.sum(abs(residual[:, keep]) ** 2) / n),
            )
    return out


def forecast(law, case, n, offset, screen):
    state = t.stellar(law, case)
    theta = state["theta"] * (1 + offset / 1000)
    lib = t.basis(law, n)

    def design(y):
        return t.design(y, theta, screen / 100, lib)

    y = r.archive(r.TRAIN)
    cal = calibration(y)
    choice = c.train(design(y), y)
    forecasts = {}
    for i, k in enumerate(DAYS):
        y = r.archive(k)
        z = t.predict(design(y), choice["profile"], choice["asym"])
        if choice["sign"] < 0:
            z = z.conj()
        forecasts[k] = score(
            y,
            z,
            cal,
            k == r.HOLD or (case == "primary" and (n, offset, screen) == t.NOMINAL),
        )
        report(i + 1, len(DAYS), "April 7 reductions")
    return dict(
        law=law,
        case=case,
        n=n,
        offset=offset,
        screen=screen,
        theta=theta,
        choice=choice,
        scores=forecasts,
    )


def reduce(packets):
    fields = ("law", "case", "n", "offset", "screen")
    expected = {
        f
        for l, k in product(LAWS, c.joint.CASES)
        for f in product([l], [k], c.LEVELS, c.offsets(k), t.SCREENS)
    }
    results = {}
    for p, files in packets:
        a = files["observer.json"]
        key = tuple(a[k] for k in fields)
        if key != tuple(p[k] for k in fields):
            raise ValueError("settings")
        expected.remove(key)
        results[key] = a["scores"]
    if expected:
        raise ValueError("incomplete")
    paired = []
    for key, x in sorted(results.items()):
        law, case, n, offset, screen = key
        gr = results[("gr", *key[1:])]
        if law == "gr":
            continue
        row = dict(zip(fields, key))
        row["scores"] = {}
        for k in DAYS:
            q, ref = x[k], gr[k]
            if q["n"] != ref["n"] or q["new"] != ref["new"]:
                raise ValueError("unpaired")
            data = {u: q[u] - ref[u] for u in METRICS}
            data["orientation"] = q["day"] - q["opposite"]
            if "omit" in q:
                data["omit"] = {
                    e: v["day"] - ref["omit"][e]["day"] for e, v in q["omit"].items()
                }
                signed = np.array([v - ref["bins"][b] for b, v in q["bins"].items()])
                # Preserve the sign of the deleted total. No independence assumption.
                remaining = signed.sum() - signed
                data["delete_bin_total"] = [
                    float(remaining.min()),
                    float(remaining.max()),
                ]
            row["scores"][k] = data
        paired.append(row)
    return dict(
        nominal={l: results[(l, "primary", *t.NOMINAL)] for l in LAWS}, paired=paired
    )


def main(action, *args):
    if action == "forecast":
        evidence("observer", forecast(*args[:2], *map(int, args[2:])))
    elif action == "score":
        packets, hashes = parents("motion-radio")
        evidence("observer", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
