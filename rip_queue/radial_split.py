"""Interference attribution on full detectors and separately on three equal-energy waves."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from functools import cache
import json, sys
import numpy as np
from scipy.special import spherical_jn
from . import radial_detector as r
from .data import save, sha
from .g_return import jsonable

ROOT = r.ROOT
SPIN = r.p.third.WEIGHT
JS = (5, 6, 7)
LIMIT = r.f.LIMIT


def expand(b, q, m):
    return np.stack(
        (
            abs(b) ** 2,
            np.tensordot(m, 2 * (b.conj() * q).real, axes=1),
            np.tensordot(m, abs(q) ** 2, axes=1),
        )
    )


def pair(y):
    return np.stack(
        (y[..., 0, :].sum(axis=-1), y[..., 1:, :].sum(axis=(-1, -2))), axis=-1
    )


def excess(y):
    return y[..., 0] - LIMIT * y[..., 1]


def layers(doc, data):
    if np.any(data["inc"]):
        raise ValueError("Unexpected released intensity")
    mass = data["mass"] / sum(data["mass"])
    ki = data["ki"]
    c = np.cos(np.deg2rad(40))
    weight = data["speeds"][1:, None] * np.array([1.0, 1.0, 2.0])[:, None] * SPIN
    # Analytic direct amplitude and the same finite partial-wave subtraction.
    base = np.zeros((3, 2), complex)
    direct = np.zeros((113, 3, 2), complex)
    ret = np.zeros((len(mass), 113, 3, 2), complex)
    for h in (1, 2):
        k = ki * data["speeds"][h]
        q = np.sqrt(ki**2 + k**2 - 2 * ki * k * c)
        z = -2 * (spherical_jn(h - 1, q * data["edge"]) @ data["overlaps"][h]) / q**2
        if h == 1:
            base[0] = z
        else:
            base[1] = 1j * z * np.sqrt(3) * (ki - k * c) / q
            base[2] = 1j * z * np.sqrt(1.5) * k * np.sqrt(1 - c * c) / q
    for i, (j, h, ell) in enumerate(data["labels"].tolist()):
        col = r.p.cs.fr.fa.amplitudes(ki, ki * data["speeds"][h], j, ell, h - 1, [40])[
            0, :, None
        ]
        sl = slice(h - 1, h - 1 + len(col))
        direct[j, sl] += col * data["cols"][i, :2]
        base[sl] -= col * data["cols"][i, 2]
        ret[:, j, sl] += col * data["delta"][:, i, None, :]
    total = base + direct.sum(axis=0) + ret.sum(axis=1)
    y = mass @ pair(weight * abs(total) ** 2)
    np.testing.assert_allclose(
        y, doc["tests"][r.NAME]["counts"][61], rtol=0.0, atol=1.0e-11
    )
    return dict(
        base=base, weight=weight, direct=direct, ret=ret, amp=total, y=y, mass=mass
    )


def compare(old, new):
    a, b = layers(*old), layers(*new)
    for name in ["base", "weight", "mass"]:
        np.testing.assert_allclose(a[name], b[name], rtol=0.0, atol=1.0e-10)
    np.testing.assert_array_equal(old[1]["ids"], new[1]["ids"])
    d = b["direct"] - a["direct"]
    q = b["ret"] - a["ret"]
    m = a["mass"]
    # Re[(A+B)* (B-A)] allocates the intensity change exactly, including interference.
    unit = (a["amp"] + b["amp"]).conj()[:, None] * a["weight"]
    by_event = np.stack(((unit * d).real, (unit * q).real), axis=1)
    block = np.tensordot(m, by_event, axes=1)
    by_j = pair(block.sum(axis=0))
    err = np.max(abs(b["y"] - a["y"] - by_j.sum(axis=0)))
    if err > 1.0e-10:
        raise ArithmeticError(err)
    spin = block[:, :, 0, :] - LIMIT * block[:, :, 1:, :].sum(axis=2)
    return dict(
        error=err,
        parts=pair(block.sum(axis=1)),
        by_j=by_j,
        excess=excess(by_j),
        spin=spin,
        full=block,
        ids=old[1]["ids"],
        event=excess(pair(by_event.sum(axis=(1, 2)))) * m,
        margins=excess(np.array([a["y"], b["y"]])),
        ratios=[v["y"][0] / v["y"][1] for v in (a, b)],
    )


@cache
def projector(k, e):
    cfg = r.w.config(k, 0)
    d = json.loads(
        json.dumps(r.rec.born.calculate(34 if k == "A" else 36, ROOT, e, config=cfg))
    )
    # Bound-state orbitals and indices do not depend on the appended g functions.
    return d, [r.p.third.td.integrals.generate_projector(d, i) for i in (224, 320)]


def local(k, n, e):
    """Report only contributions of the three selected partial waves at this energy."""
    t = r.freeze()
    ids, w = zip(*t["mix"])
    w = np.array(w) / sum(w)
    waves = {j: r.wave(k, n, e, j) for j in JS}
    files = {j: [str(r.path(k, n, e, j)), sha(r.path(k, n, e, j))] for j in JS}
    d, proj = projector(k, e)
    cat = r.catalog()
    delta = {j: [] for j in JS}
    release = {j: [] for j in JS}
    defect = 0.0
    for i in ids:
        z, rel = r.p.cs.fr.scatter(waves, cat[i])
        for j in JS:
            if len(z[j]) != 1 or np.any(
                rel[j][:, waves[j]["orbitals"][waves[j]["labels"][:, 0], 2] < 0]
            ):
                raise ValueError("Not a single coherent return")
            delta[j].append(z[j][0])
            release[j].append(rel[j])
            defect = max(
                defect,
                np.max(
                    abs(
                        (abs(waves[j]["start"] + z[j][0]) ** 2 + rel[j]).sum(axis=1) - 1
                    )
                ),
            )
    ki = d["ki"]
    speed = np.array([d["k"][str(a)] / ki for a in list(waves[6]["visible"])[1:]])
    weights = speed[[0, 1, 1], None] * np.array([1, 1, 2])[:, None] * SPIN
    angular = np.zeros((3, 3, 2), complex)
    returns = np.zeros((len(w), 3, 3, 2), complex)
    integrals = np.zeros((3, 3, 3, 2))
    before = np.zeros((3, 3, 2))
    extra = {}
    error = 0.0
    for h, j in enumerate(JS):
        wave = waves[j]
        ix = {tuple(row): i for i, row in enumerate(wave["labels"])}
        v = wave["orbitals"]
        g = v[wave["labels"][:, 0], 0] == 4
        positive = v[wave["labels"][:, 0], 2] > 0
        b = wave["start"]
        loads = np.stack(delta[j])
        flux = np.tensordot(w, abs(b + loads) ** 2 + np.stack(release[j]), axes=1)
        extra[j] = dict(
            open=len(ix),
            g=int(g.sum()),
            g_positive=int(sum(g & positive)),
            levels=v[v[:, 0] == 4, 2],
            g_flux=np.stack(
                [((abs(b) ** 2)[:, g]).sum(axis=1), flux[:, g].sum(axis=1)]
            ),
            positive=np.stack(
                [(abs(b[:, positive]) ** 2).sum(axis=1), flux[:, positive].sum(axis=1)]
            ),
        )
        for (a, l, first), low, high in zip(
            d["born"][str(j)], *(p["projected"][str(j)] for p in proj), strict=True
        ):
            state = r.p.third.tag(d, a)
            if state not in ("2s", "2p", "3s"):
                continue
            idx = ix[a, l]
            for p0 in (low, high):
                if p0[:2] != [a, l] and tuple(p0[:2]) != (a, l):
                    raise ValueError("Projected sector mismatch")
            error = max(error, abs(complex(*low[2:]) - complex(*high[2:])))
            if "born" in wave:
                error = max(error, abs(wave["born"][idx] - 1j * first))
            s = b[:, idx]
            z = loads[:, :, idx]
            full = s - 1j * first + complex(*high[2:])
            fac = np.pi * (2 * j + 1) / ki**2 * SPIN
            ix0 = ("2s", "2p", "3s").index(state)
            integrals[h, ix0] += fac * expand(full, z, w)
            before[h, ix0] += fac * abs(s) ** 2
            if ix0 < 2:
                column = r.p.cs.fr.fa.amplitudes(ki, d["k"][str(a)], j, l, ix0, [40])[
                    0, :, None
                ]
                sl = slice(ix0, ix0 + len(column))
                angular[h, sl] += column * full
                returns[:, h, sl] += column * z[:, None, :]
    if n in (0, 1, 4) and e == 54.4:
        known = r.rec.read(r.rec.f.ROOT / "g.json")["tests"][k][str(n)]
        error = max(error, abs(before[1, 1].sum() - known))
    if error > 1.0e-8 or defect > 1.0e-7:
        raise ArithmeticError((error, defect))
    joint = weights * expand(angular.sum(axis=0), returns.sum(axis=1), w)
    by_j = weights * expand(angular, returns, w)
    check = w @ pair(weights * abs(angular.sum(axis=0) + returns.sum(axis=1)) ** 2)
    np.testing.assert_allclose(pair(joint.sum(axis=0)), check, rtol=0.0, atol=1.0e-11)
    return dict(
        k=k,
        n=n,
        e=e,
        inputs=files,
        exits=extra,
        error=error,
        defect=defect,
        raw=before,
        integral=integrals,
        joint=joint,
        individual=by_j,
        cross=joint - by_j.sum(axis=1),
        counts=check,
        terms=pair(joint),
        partial_3s=integrals[:, 2].sum(),
        contributions=np.array(
            [
                w[i]
                * np.array(
                    [
                        pair(
                            weights
                            * abs(angular.sum(axis=0) + returns[i].sum(axis=0)) ** 2
                        )
                    ]
                )
                for i in range(len(w))
            ]
        )[:, 0],
        ids=ids,
    )


def run(k, n, tag):
    name = f"subset-{k}{n}-{tag}"
    y = local(k, n, r.w.ENERGY[tag])
    y.update(
        code=sha(__file__),
        detector=sha(r.__file__),
        protocol=sha(ROOT / "frozen.sha256"),
    )
    save(ROOT / (name + ".json"), jsonable(y))
    print(name, y["counts"], y["partial_3s"], y["error"], flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        run(key[0], int(key[1]), key[2])
