"""Break only the antipodal ambiguity on April 6. Predict all April 7 triangles."""

from itertools import combinations, product as grid
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents
from rip_queue.progress import report
from gravity.orbits.s2_redshift import joint
from gravity.orbits.s2_redshift.centre import radio as r, transfer as t

LAWS = ("harmonic", "exp", "gr")
TRAIN = ("AA", "AZ", "LM")
CANON = [j for j, (_, angle) in enumerate(r.ASYM) if angle < 180]
LEVELS = (112, 224)


def offsets(case):
    return t.OFFSETS if case in t.CASES else (0,)


def triangles(y):
    obs = {(time, a, b): i for i, (time, a, b) in enumerate(zip(y.time, y.t1, y.t2))}
    if len(obs) != len(y.time) or any(a >= b for a, b in zip(y.t1, y.t2)):
        raise ValueError("Check baseline order or duplicate")
    times = sorted(set(y.time))
    result = {}
    for key in combinations(sorted(set(y.t1 + y.t2)), 3):
        a, b, c = key
        rows = np.array(
            [
                [obs.get((time, u, v), -1) for u, v in ((a, b), (b, c), (a, c))]
                for time in times
            ]
        )
        rows = rows[(rows >= 0).all(axis=1)]
        if len(rows):
            result[key] = rows.T
    return result


def separate(key):
    return len(set(key) & set(TRAIN)) < 2


def product(z, idx):
    a, b, c = idx
    return z[a] * z[b] * z[c].conj()


def pick(z, y, idx):
    p = product(z, idx)
    # Opposite images have conjugate visibilities. Minimize complex squared loss.
    return -1 if np.dot(p.imag, product(y.z, idx).imag) < 0 else 1


def train(D, y):
    # One representative per antipodal pair. No floating point tie-breaking across signs.
    costs = np.array(
        [
            t.loss(t.feature(y, D, i)[CANON], y.observed).mean(axis=-1)
            for i in range(len(r.PROFILES))
        ]
    )
    i, j = np.unravel_index(costs.argmin(), costs.shape)
    best = t.choice(i, CANON[j], costs[i, j])
    z = t.predict(D, i, CANON[j])
    return dict(best, sign=pick(z, y, r.triples(y)))


def measure(z, y, full):
    all_rows = {}
    held = []
    for key, idx in triangles(y).items():
        v, b = product(z, idx), product(y.z, idx)
        e = v - b
        result = dict(
            n=len(e),
            real=float(e.real.mean()),
            imag=float(e.imag.mean()),
            mse=float(np.mean(abs(e) ** 2)),
            opposite=float(np.mean(abs(v.conj() - b) ** 2)),
            separate=separate(key),
        )
        if full:
            result["signed"] = np.column_stack(
                (y.time[idx[0]], e.real, e.imag)
            ).tolist()
        all_rows["-".join(key)] = result
        if separate(key):
            held.append(result)
    if not held:
        raise ValueError("No reserved triangle")

    # Give each simultaneous triangle sample one vote. Shared edges imply covariance.
    def weighted(k):
        return sum(x["n"] * x[k] for x in held) / sum(x["n"] for x in held)

    return dict(
        triangles=all_rows,
        held=sum(x["n"] for x in held),
        mse=weighted("mse"),
        opposite=weighted("opposite"),
        power=float(t.loss(y.mean(abs(z) ** 2), y.observed).mean()),
    )


def forecast(law, case, n, offset, screen):
    state = t.stellar(law, case)
    theta = state["theta"] * (1 + offset / 1000)
    lib = t.basis(law, n)
    y = r.archive(r.TRAIN)
    best = train(t.design(y, theta, screen / 100, lib), y)
    scores = {}
    for j, key in enumerate(r.INDEX):
        y = r.archive(key)
        z = t.predict(
            t.design(y, theta, screen / 100, lib), best["profile"], best["asym"]
        )
        if best["sign"] < 0:
            z = z.conj()
        full = case == "primary" and (n, offset, screen) == t.NOMINAL and key == r.HOLD
        scores[key] = measure(z, y, full)
        report(j + 1, len(r.INDEX), "visibility tables")
    return dict(
        law=law,
        case=case,
        n=n,
        offset=offset,
        screen=screen,
        state=state,
        theta=theta,
        chosen=best,
        scores=scores,
    )


def reduce_panel(law, case, packets):
    expected = set(grid(LEVELS, offsets(case), t.SCREENS))
    rows = []
    for p, f in packets:
        a = f["triangles.json"]
        key = (a["n"], a["offset"], a["screen"])
        if (
            (p["law"], p["case"]) != (law, case)
            or any(a[k] != v for k, v in p.items())
            or key not in expected
            or set(a["scores"]) != set(r.INDEX)
        ):
            raise ValueError("Invalid run")
        expected.remove(key)
        rows.append(
            dict(
                n=key[0],
                offset=key[1],
                screen=key[2],
                chosen=a["chosen"],
                state=a["state"],
                scores={
                    k: {i: v for i, v in row.items() if i != "triangles"}
                    for k, row in a["scores"].items()
                },
            )
        )
    if expected:
        raise ValueError("Missing triangle experiment")
    return dict(
        case=case,
        law=law,
        rows=sorted(rows, key=lambda a: (a["n"], a["offset"], a["screen"])),
    )


def compare(packets):
    panels = {}
    for p, f in packets:
        a = f["closure.json"]
        key = (p["law"], p["case"])
        if key in panels or (a["law"], a["case"]) != key:
            raise ValueError("Mixed inputs")
        panels[key] = a["rows"]
    if set(panels) != set(grid(LAWS, joint.CASES)):
        raise ValueError("Missing panel")
    delta = []
    for law, case in grid(LAWS[:-1], joint.CASES):
        for x, y in zip(panels[law, case], panels["gr", case], strict=True):
            keys = ("n", "offset", "screen")
            if any(x[k] != y[k] for k in keys):
                raise ValueError("Unpaired conditions")

            def diffs(table):
                u, v = x["scores"][table], y["scores"][table]
                if u["held"] != v["held"]:
                    raise ValueError("Triangle count changed")
                return dict(
                    held=u["held"],
                    mse=u["mse"] - v["mse"],
                    power=u["power"] - v["power"],
                    sign_cost=u["mse"] - u["opposite"],
                    gr_sign_cost=v["mse"] - v["opposite"],
                )

            delta.append(
                dict(
                    law=law,
                    case=case,
                    **{k: x[k] for k in keys},
                    tables={k: diffs(k) for k in r.INDEX}
                )
            )
    return dict(
        primary=[
            x
            for x in delta
            if x["case"] == "primary"
            and (x["n"], x["offset"], x["screen"]) == t.NOMINAL
        ],
        hold=r.HOLD,
        training=r.TRAIN,
        paired=delta,
    )


def main(action, *args):
    if action == "forecast":
        evidence("triangles", forecast(*args[:2], *map(int, args[2:])))
    elif action == "panel":
        packets, hashes = parents("grsr-visibility")
        evidence("closure", dict(reduce_panel(*args, packets), inputs=hashes))
    elif action == "score":
        packets, hashes = parents("grsr-triangles")
        evidence("comparison", dict(compare(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
