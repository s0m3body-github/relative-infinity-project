"""Partial-wave accounting at fixed probabilities for the withheld 40 degree ratio."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from itertools import combinations
import numpy as np
from . import g_forecast as p
from .data import save, sha
from .g_return import jsonable

ROOT, rec = p.ROOT, p.rec
LIMIT = p.cs.st.h.km.ROWS[61]["upper"]


def trial():
    for line in (ROOT / "forty.sha256").read_text().splitlines():
        digest, file = line.split()
        if sha(file) != digest:
            raise ValueError("Changed trial")
    return rec.read(ROOT / "isolate.json")["tests"]["H4-40"]


def allocate(old, new, parts):
    return ((old + new).conj() * parts).real


def pair(power):
    return np.stack(
        [power[..., 0, :].sum(axis=-1), power[..., 1:, :].sum(axis=(-1, -2))], axis=-1
    )


class Detector:
    def __init__(self, k, scope):
        d = self.d = rec.assemble(k, scope).d
        idx = d.det.angles.index(40)
        assert d.det.ix[0][61] == idx
        self.bg = d.base[idx, 1:]
        self.direct = np.zeros((113, 3, 2), complex)
        self.w = d.speed[idx, 1:, None] * p.third.WEIGHT * np.array([1, 1, 2])[:, None]
        self.modes = [
            (j, i, slice(h - 1, h - 1 + col.shape[1]), col[idx, :, None])
            for j, i, h, col in d.modes
            if h in (1, 2)
        ]
        for j in range(113):
            for target, ell, s, t, first in d.run["partials"]["54.4"][str(j)][
                "columns"
            ]:
                if target not in (1, 2):
                    continue
                l = target - 1
                col = p.cs.fr.fa.amplitudes(
                    d.ki, d.ki * d.speed[idx, target], j, ell, l, [40]
                )[0]
                self.direct[j, l : 2 * l + 1] += col[:, None] * np.array(
                    [complex(*s), complex(*t)]
                )

    def event(self, item):
        z, r = p.cs.fr.scatter(self.d.packets, item)
        ret = np.zeros_like(self.direct)
        released = np.zeros(self.direct.shape)
        for j, k, sl, col in self.modes:
            assert len(z[j]) == 1
            ret[j, sl] += col * z[j][0, :, k]
            released[j, sl] += abs(col) ** 2 * r[j][:, k]
        amp = self.bg + ret.sum(axis=0)
        y = self.w * (abs(amp) ** 2 + released.sum(axis=0))
        direct = self.d.counts(z, r)[61]
        np.testing.assert_allclose(pair(y), direct, rtol=0.0, atol=1.0e-11)
        return amp, ret, released, direct


def reversions(y, alone, cross, sets):
    v = y + (alone - y)[sets].sum(axis=1)
    for i, j in combinations(range(sets.shape[1]), 2):
        v += cross[sets[:, i], sets[:, j]]
    return v


def profile(k, cat, t):
    left, middle, right = [Detector(k, v) for v in ("base", "middle", "full")]
    w = left.w
    np.testing.assert_allclose(w, right.w, rtol=0.0, atol=1.0e-14)
    direct = right.direct - left.direct
    err = np.max(abs(right.bg - left.bg - direct.sum(axis=0)))
    if err > 1.0e-10:
        raise ArithmeticError(("Different background", err))
    weights = t["trial"]
    total = sum(v for i, v in weights)
    budget = np.zeros((3, 113, 3, 2))
    revert = np.zeros((113, 2))
    cross = np.zeros((113, 113, 2))
    score = np.zeros((3, 2))
    selected = slice(4, 10)
    check = 0.0
    for i, mass in weights:
        v = mass / total
        a, ar, al, ay = left.event(cat[i])
        b, br, bl, by = right.event(cat[i])
        _, _, _, cy = middle.event(cat[i])
        score += v * np.stack([ay, cy, by])
        delta = br - ar
        inc = bl - al
        budget += v * w * np.stack([allocate(a, b, direct), allocate(a, b, delta), inc])
        da = direct + delta
        cross += 2 * v * pair(w * (da[:, None].conj() * da[None, :]).real)
        revert += v * pair(w * (abs(b - da) ** 2 + bl.sum(axis=0) - inc))
        pred = pair(
            w
            * (
                abs(a + da[selected].sum(axis=0)) ** 2
                + al.sum(axis=0)
                + inc[selected].sum(axis=0)
            )
        )
        check = max(check, max(abs(pred - cy)))
    for idx, name in ((0, "atom-" + k), (-1, "atom-" + k + "4")):
        check = max(check, max(abs(score[idx] - t["scores"][name]["counts"][61])))
    net = pair(budget.sum(axis=0))
    for idx, ids in [(0, range(113)), (1, [j for j in range(113) if not 4 <= j <= 9])]:
        r = reversions(score[2], revert, cross, np.array([ids]))
        check = max(check, max(abs(r[0] - score[idx])))
    check = max(check, max(abs((score[2] - score[0]) - net.sum(axis=0))))
    if check > 1.0e-10:
        raise ArithmeticError(check)
    change = net[:, 0] - LIMIT * net[:, 1]
    search = {}
    if k == "H":
        for n in (1, 2, 3):
            ids = np.array(list(combinations(range(113), n)))
            r = reversions(score[2], revert, cross, ids)
            if np.min(r[:, 1]) <= 0:
                raise ValueError("Nonpositive 2p response")
            ratio = r[:, 0] / r[:, 1]
            ix = np.argmin(ratio)
            inside = (ratio >= p.cs.st.h.km.ROWS[61]["lower"]) & (ratio <= LIMIT)
            search[n] = dict(
                trials=len(ids),
                best=ids[ix],
                minimum=ratio[ix],
                passes=inside.sum(),
                examples=ids[inside][:12],
            )
            print(n, search[n], flush=True)
    result = dict(
        reversion_search=search,
        error=check,
        background_error=err,
        detector=score,
        ratios=score[:, 0] / score[:, 1],
        margins=score[:, 0] - LIMIT * score[:, 1],
        by_j=net,
        change=change,
        full=budget,
        revert=revert,
        restored=np.flatnonzero(revert[:, 0] <= LIMIT * revert[:, 1]),
        parts=pair(budget.sum(axis=1)),
    )
    print(
        k,
        result["ratios"],
        result["margins"],
        result["parts"],
        [(int(j), change[j]) for j in np.argsort(abs(change))[-6:]],
        result["restored"][:15],
        flush=True,
    )
    return result


def replay(t, best):
    """Rebuild the diagnostic detector from component archives without interpolation."""
    atom = rec.assemble("H", "full")
    old = rec.assemble("H", "base")
    d = atom.d
    for j in best["best"]:
        d.packets[j] = old.d.packets[j]
        d.run["partials"]["54.4"][str(j)] = old.d.run["partials"]["54.4"][str(j)]
        atom.blocks[j] = old.blocks[j]
    atom.d = p.cs.fr.fa.Direct(d.n, d.e, d.packets, d, d.run)
    name = "diagnostic/0.0/merged/2053"
    r = p.predict(atom, {name: dict(mix=t["trial"], level=t["level"])})["tests"][name]
    if abs(r["prediction"][61] - best["minimum"]) > 1.0e-10:
        raise ArithmeticError("Inconsistent hybrid detector")
    print(
        "hybrid",
        r["prediction"][61],
        r["merged"],
        r["missed"],
        r["third"]["adjusted"]["missed"],
    )
    return r


if __name__ == "__main__":
    t = trial()
    cat = p.cs.fr.catalog()
    out = dict(
        code=sha(__file__),
        source=sha(ROOT / "forty.sha256"),
        limit=LIMIT,
        axes=[
            ["direct", "return", "release"],
            "J",
            ["s", "p0", "p1 pair"],
            ["singlet", "triplet"],
        ],
        tests={k: profile(k, cat, t) for k in "AH"},
    )
    out["direct_replay"] = replay(t, out["tests"]["H"]["reversion_search"][3])
    save(ROOT / "forty.json", jsonable(out))
