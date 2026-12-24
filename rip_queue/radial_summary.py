"""Fixed readout, signed changes and offset controls on the matched radial bases."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import radial_split as s
from .data import save, sha
from .g_return import jsonable

r, ROOT = s.r, s.ROOT
ROWS = (0, 8, 14, 15, 61, 96, 100, 105)


def score(doc, key=r.NAME):
    y = doc["tests"][key]
    h = y["third"]
    if len(y["prediction"]) != 106 or len(h["prediction"]) != 20:
        raise ValueError("Incomplete panel")
    return dict(
        merged=y["merged"],
        missed=y["missed"],
        original=y["original"],
        absolute=y["absolute"],
        S40=y["counts"][61][0],
        P40=y["counts"][61][1],
        R40=y["prediction"][61],
        E40=s.excess(np.array(y["counts"][61])),
        rows={i: [y["prediction"][i], y["signed"][i]] for i in ROWS},
        nominal=h["original"]["passes"],
        adjusted=h["adjusted"]["passes"],
        level=h["scale"],
        third_misses=h["adjusted"]["missed"],
        three_s=h["prediction"][17],
        signs=[h["original"]["signed"][17], h["adjusted"]["signed"][17]],
        native=h["prediction"][17] <= min(doc["thresholds"]) * h["scale"] / 1.25,
        least=h["least"],
    )


def changes(old, new):
    if old[0]["target"] != new[0]["target"]:
        raise ValueError("Use the same lower orbitals")
    v = s.compare(old, new)
    total = np.diff(v["margins"])[0]
    spin = v["spin"].sum(axis=(0, 1))
    layer = s.excess(v["parts"])
    waves = v["excess"]
    np.testing.assert_allclose(
        [sum(u) for u in (spin, layer, waves, v["event"])],
        total,
        rtol=0.0,
        atol=1.0e-10,
    )
    # Corrections about the old amplitude. The cross term belongs to neither
    # amplitude alone. The midpoint identity above splits it equally.
    a, b = [s.layers(*p) for p in (old, new)]
    d = (b["direct"] - a["direct"]).sum(axis=0)
    q = (b["ret"] - a["ret"]).sum(axis=1)
    terms = [2 * (a["amp"].conj() * v).real for v in (d, q)]
    terms.extend([abs(d + np.zeros_like(q)) ** 2, abs(q) ** 2, 2 * (d.conj() * q).real])
    mix = np.stack([a["mass"] @ s.pair(a["weight"] * item) for item in terms])
    np.testing.assert_allclose(
        np.stack([mix[0] + mix[2] + mix[4] / 2, mix[1] + mix[3] + mix[4] / 2]),
        v["parts"],
        rtol=0.0,
        atol=1.0e-10,
    )
    return dict(
        total=total,
        spin=spin,
        layer=layer,
        waves=waves,
        interference=mix,
        **{
            k: v[k]
            for k in (
                "parts",
                "error",
                "by_j",
                "full",
                "event",
                "ids",
                "ratios",
                "margins",
            )
        },
        spin_by_wave=v["spin"],
    )


def subset(k, n, tag):
    b = r.rec.read(ROOT / f"subset-{k}{n}-{tag}.json")
    if (b["k"], b["n"], b["e"], b["code"]) != (k, n, r.w.ENERGY[tag], sha(s.__file__)):
        raise ValueError("Unexpected sector")
    np.testing.assert_allclose(
        np.array(b["contributions"]).sum(axis=0), b["counts"], rtol=0.0, atol=1.0e-11
    )
    e = b["exits"]["6"]
    return dict(
        energy=b["e"],
        counts=b["counts"],
        partial_3s=b["partial_3s"],
        raw=sum(b["raw"][1][1]),
        g=e["g"],
        positive=e["g_positive"],
        levels=e["levels"],
        integral=np.array(b["integral"]).sum(axis=(0, -1)),
        defect=b["defect"],
        error=b["error"],
    )


def study():
    result = dict(
        code=sha(__file__),
        detector=sha(r.__file__),
        split=sha(s.__file__),
        order=[
            "old with background change",
            "old with return change",
            "background change squared",
            "return change squared",
            "cross term",
        ],
        full={},
        pivot={},
        differences={},
        subsets={},
        offsets={},
        forecasts={},
        bounds={},
        ref={i: r.rows()[i] for i in ROWS},
    )
    for k in "AH":
        full = {n: r.load(k, n) for n in (0, 4, 7)}
        base = full[4]
        for n in (0, 1, 4, 6, 7):
            name = k + str(n)
            pivot = r.load(k, n, "pivot") if n != 4 else base
            result["pivot"][name] = score(pivot[0])
            result["subsets"][name] = subset(k, n, "c")
            if n != 4:
                result["differences"][k + f"4-pivot{n}"] = changes(base, pivot)
            if n not in full:
                continue
            doc = full[n][0]
            y = result["full"][name] = score(doc)
            error = max(
                doc["inputs"]["defect"],
                doc["inputs"]["born_error"],
                *doc["checks"].values(),
                float(full[n][1]["flux"]),
            )
            result["bounds"][name] = error
            if error > 1.0e-7:
                raise ArithmeticError("Defect")
            if n == 7:
                result["forecasts"][name] = {
                    key: score(doc, key) for key in doc["tests"] if key != r.NAME
                }
            print(
                name,
                y["R40"],
                y["E40"],
                y["missed"],
                y["three_s"],
                y["third_misses"],
                flush=True,
            )
        for start, end in ((0, 4), (4, 7), (0, 7)):
            result["differences"][k + f"{start}-full{end}"] = changes(
                full[start], full[end]
            )
        result["differences"][k + "pivot7-full7"] = changes(
            r.load(k, 7, "pivot"), full[7]
        )
        y = result["offsets"][k] = {tag: subset(k, 7, tag) for tag in "abc"}
        for l, h in ("ab", "bc", "ac"):
            y[l + h] = {
                t: np.array(y[h][t]) - np.array(y[l][t])
                for t in ("counts", "partial_3s", "raw", "integral")
            }
    save(ROOT / "summary.json", jsonable(result))


if __name__ == "__main__":
    study()
