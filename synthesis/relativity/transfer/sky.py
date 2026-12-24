"""Direction scan using only station positions, optical arm geometry and a Livingston filter."""

from pathlib import Path
import sys, hashlib
import numpy as np
from scipy import stats
from rip_queue.parallel_reductions import parents
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from . import arrival as a

POINTS = 196608
BLOCKS = 384
WIDTH = POINTS // BLOCKS
SPEEDS = (0.0, 0.9, 1.0, 1.1)
LOC = np.array([s["location"] for s in a.SITES])
X, Y = (np.array([s[key] for s in a.SITES]) for key in ("x_arm", "y_arm"))


def load():
    f = Path(__file__).parent / "sky.npy"
    if (
        hashlib.sha256(f.read_bytes()).hexdigest()
        != "2d3bd87b662a61ac9656ea26f784b2bfa3967c764c2c53fade49b319c1101764"
    ):
        raise ValueError("strain product checksum")
    z = np.load(f, allow_pickle=False)
    if z.shape != (69, 3, len(a.FREQ)):
        raise ValueError("changed windows")
    return z


def directions(i, k):
    z = 1 - 2 * (i + 0.5) / POINTS
    az = np.pi * (3 - np.sqrt(5)) * i + k * 1.381
    r = np.sqrt(1 - z * z)
    return np.column_stack((r * np.cos(az), r * np.sin(az), z))


def delays(pts):
    return -pts @ (LOC - LOC[1]).T / a.C


def null(pts, law):
    east = np.column_stack((-pts[:, 1], pts[:, 0], np.zeros(len(pts))))
    east /= np.linalg.norm(east, axis=1)[:, None]
    north = np.cross(pts, east)

    def terms(axis):
        u, v, w = east @ axis.T, north @ axis.T, pts @ axis.T
        if law == "tensor":
            return np.array([u * u - v * v, 2 * u * v])
        if law == "vector":
            return np.array([2 * w * u, 2 * w * v])
        raise ValueError(law)

    weights = np.cross(*(terms(X) - terms(Y)))
    norm = np.linalg.norm(weights, axis=1)
    if min(norm) < 1e-12:
        raise ArithmeticError("rank-deficient detector geometry")
    return weights / norm[:, None]


def evaluate(z, pts, slow):
    # Three fixed bands and their exact subdivision. Apply the delay to
    # every Fourier coefficient before adding within the band.
    shift = delays(pts) * slow
    f = a.FREQ
    edges = np.searchsorted(f, [90, 105, 120, 140, 160, 195, 231])
    bands = np.empty((len(pts), len(z), 3, 6), complex)
    for j in range(3):
        if j == 1 or slow == 0:
            bands[:, :, j, :] = np.add.reduceat(z[:, j], edges[:-1], axis=1)
            continue
        for g, (l, h) in enumerate(zip(edges, edges[1:])):
            phase = np.exp(2j * np.pi * shift[:, j, None] * f[l:h])
            bands[:, :, j, g] = phase @ z[:, j, l:h].T
    out = {}
    for law in ("tensor", "vector"):
        q = np.einsum("btsf,bs->btf", bands, null(pts, law))
        for k, mix in [(1, q[:, :, ::2] + q[:, :, 1::2]), (2, q)]:
            data = a.stack(mix)
            n = data.shape[1] - 1
            background = data[:, 1:]
            mean = background.mean(axis=1)
            dif = background - mean[:, None]
            cov = dif.transpose(0, 2, 1) @ dif * ((1 + 1 / n) / (n - 1))
            out[f"{law}/{k}"] = a.distance(data[:, 0] - mean, cov)
    return out


def threshold(name):
    dim = 6 * int(name.split("/")[1])
    return float(dim * 67 / (68 - dim) * stats.f.ppf(0.95, dim, 68 - dim))


def packet(block):
    z = load()
    ids = np.arange(block * WIDTH, (block + 1) * WIDTH)
    output = {}
    for k in (0, 1):
        pts = directions(ids, k)
        for j, s in enumerate(SPEEDS):
            scores = evaluate(z, pts, s)
            # Evaluate the previously known optical direction only as a check.
            target = evaluate(z, a.SKY[:1], s)
            for name, d in scores.items():
                ref = float(target[name][0])
                near = int(np.argmin(d))
                output[f"{k}/{s}/{name}"] = dict(
                    target=ref,
                    threshold=threshold(name),
                    best=float(d[near]),
                    index=int(ids[near]),
                    lower=int(sum(d < ref)),
                    accepted=int(sum(d <= threshold(name))),
                    values=d.tolist(),
                )
            report(
                k * len(SPEEDS) + j + 1, 2 * len(SPEEDS), "sky and delay combinations"
            )
    return dict(block=block, rows=output)


def reduce(packets):
    data = {}
    for p, f in packets:
        a0 = f["sky.json"]
        if p["block"] != a0["block"] or a0["block"] in data:
            raise ValueError("duplicate block")
        data[a0["block"]] = a0["rows"]
    if set(data) != set(range(BLOCKS)):
        raise ValueError("incomplete")
    out = {}
    for key in data[0]:
        rows = [data[b][key] for b in range(BLOCKS)]
        k = int(key.split("/")[0])
        v = np.array([x["values"] for x in rows]).ravel()
        if len(v) != POINTS or not np.isfinite(v).all():
            raise ValueError("score grid")
        best = int(v.argmin())
        d = directions(np.array([best]), k)[0]
        ref, lim = rows[0]["target"], rows[0]["threshold"]
        if max(abs(x["target"] - ref) for x in rows) > 1.0e-7:
            raise ArithmeticError("optical point")
        accepted = v <= lim

        def dist(mask):
            u = directions(np.flatnonzero(mask), k) @ a.SKY[0]
            return (
                float(np.degrees(np.arccos(min(float(u.max()), 1.0))))
                if len(u)
                else None
            )

        out[key] = dict(
            target=ref,
            threshold=lim,
            accepted=int(accepted.sum()),
            fraction=float(accepted.mean()),
            lower=int(sum(v < ref)),
            target_rank=float((v < ref).mean()),
            min_square=float(v[best]),
            best_xyz=d.tolist(),
            best_offset_deg=dist(v == v[best]),
            nearest_accepted_deg=dist(accepted),
            best_ra_deg=float(
                np.rad2deg(np.arctan2(d[1], d[0]) + a.DATA["gmst"]) % 360
            ),
            best_dec_deg=float(np.rad2deg(np.arcsin(d[2]))),
        )
    if len(out) != 2 * len(SPEEDS) * 4:
        raise ValueError("missing response")
    return dict(grid_points=POINTS, results=out)


def main(action, *args):
    if action == "solve":
        evidence("sky", packet(int(args[0])))
    elif action == "score":
        records, hashes = parents("transfer-sky")
        evidence("comparison", dict(reduce(records), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
