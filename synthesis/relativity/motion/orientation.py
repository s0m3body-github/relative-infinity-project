"""Train a second direction estimate using only April 6. Preserve both signs."""

from itertools import product
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents
from rip_queue.progress import report
from . import radio as m

r, t = m.r, m.t
DRAWS = 2048


def choose(old, flipped):
    def sign(a, b):
        return 1 if a["day"] <= b["day"] else -1

    change = np.array([v - flipped["bins"][k] for k, v in sorted(old["bins"].items())])
    rng = np.random.default_rng(20261216)
    draws = rng.choice(change, size=(DRAWS, len(change)), replace=True).sum(axis=1)
    return dict(
        direction=sign(old, flipped),
        margin=old["day"] - flipped["day"],
        deleted_baseline={
            e: sign(v, flipped["omit"][e]) for e, v in old["omit"].items()
        },
        deleted_bins=[1 if d <= 0 else -1 for d in change.sum() - change],
        retained_draws=int((draws <= 0).sum()),
        ties=int((draws == 0).sum()),
    )


def train(law, case, n, offset, screen):
    theta = t.stellar(law, case)["theta"] * (1 + offset / 1000)
    lib = t.basis(law, n)

    def design(y):
        return t.design(y, theta, screen / 100, lib)

    y = r.archive(r.TRAIN)
    d = design(y)
    cal = m.calibration(y)
    choice = m.c.train(d, y)
    symmetric = t.choose(y, d, y.observed)["round"]

    def original(d):
        z = t.predict(d, choice["profile"], choice["asym"])
        return z.conj() if choice["sign"] < 0 else z

    z = original(d)
    old = m.score(y, z, cal, True)
    flip = m.score(y, z.conj(), cal, True)
    selection = choose(old, flip)
    return (
        dict(
            theta=theta,
            calibration=cal,
            original=choice,
            round=symmetric,
            selection=selection,
            training=[old, flip],
        ),
        design,
        original,
    )


def forecast(law, case, n, offset, screen):
    state, design, original = train(law, case, n, offset, screen)
    cal = state.pop("calibration")
    direction = state["selection"]["direction"]
    scores = {}
    for j, key in enumerate(m.DAYS):
        y = r.archive(key)
        d = design(y)
        z = original(d)
        axis = t.predict(d, state["round"]["profile"], 0)

        def evaluate(v):
            out = m.score(y, v, cal, False)
            out["power"] = float(t.loss(y.mean(abs(v) ** 2), y.observed).mean())
            return out

        a, b, c = evaluate(z), evaluate(z.conj()), evaluate(axis)
        if abs(a["day"] - b["opposite"]) > 1e-10 or a["power"] != b["power"]:
            raise ArithmeticError("paired sign controls")
        scores[key] = dict(
            single=a, reverse=b, panel=a if direction == 1 else b, symmetric=c
        )
        report(j + 1, len(m.DAYS), "reserved radio reductions")
    return dict(
        state,
        parameters=dict(law=law, case=case, n=n, offset=offset, screen=screen),
        scores=scores,
    )


def reduce(packets):
    fields = ("law", "case", "n", "offset", "screen")
    expected = {
        f
        for l, k in product(m.LAWS, m.c.joint.CASES)
        for f in product([l], [k], m.c.LEVELS, m.c.offsets(k), t.SCREENS)
    }
    rows = {}
    for p, files in packets:
        a = files["orientation.json"]
        key = tuple(p[k] for k in fields)
        if a["parameters"] != p:
            raise ValueError("settings")
        expected.remove(key)
        rows[key] = a
    if expected:
        raise ValueError("incomplete")
    paired = []
    for key, a in sorted(rows.items()):
        s = a["selection"]
        out = dict(
            a["parameters"],
            direction=s["direction"],
            retained_draws=s["retained_draws"],
            margin=s["margin"],
            unstable_baselines=sum(
                v != s["direction"] for v in s["deleted_baseline"].values()
            ),
            unstable_bins=sum(v != s["direction"] for v in s["deleted_bins"]),
            tables={},
        )
        for name, table in a["scores"].items():
            ref = rows[("gr", *key[1:])]["scores"][name]
            if table["single"]["n"] != ref["single"]["n"]:
                raise ValueError("changed sample")
            panel = table["panel"]
            out["tables"][name] = dict(
                panel=panel["day"],
                minus_single=panel["day"] - table["single"]["day"],
                minus_other=panel["day"] - panel["opposite"],
                minus_reference=panel["day"] - ref["panel"]["day"],
                minus_symmetric=panel["day"] - table["symmetric"]["day"],
                power_minus_symmetric=panel["power"] - table["symmetric"]["power"],
            )
        paired.append(out)
    return dict(
        paired=paired, nominal={l: rows[(l, "primary", *t.NOMINAL)] for l in m.LAWS}
    )


def main(action, *args):
    if action == "forecast":
        evidence("orientation", forecast(*args[:2], *map(int, args[2:])))
    elif action == "score":
        packets, hashes = parents("motion-orientation")
        evidence("orientation", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
