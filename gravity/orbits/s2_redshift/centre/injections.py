"""Try to hide a different exterior by fitting only the emission profile."""

import sys
import numpy as np
from itertools import product
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from . import dynamics as d, radio as r, transfer as t

TRUTH = (
    (3.0, 0.25, 0.5, 0.0, 0),
    (5.0, 0.45, -0.5, 0.35, 45),
    (8.0, 0.65, 1.5, 0.7, 135),
)
DRAWS = 32


def best(candidates, data):
    if candidates.shape[1] != data.shape[1]:
        raise ValueError("Incompatible baselines")
    dot = data @ candidates.T
    metric = (
        (data * data).sum(axis=1)[:, None]
        + (candidates * candidates).sum(axis=1)[None, :]
        - 2 * dot
    )
    index = metric.argmin(axis=1)
    return index, np.mean((candidates[index] - data) ** 2, axis=1)


def fake(y, V, noise, rng):
    # Scalar amplitude gains shared by every baseline using the station for 30 min.
    if noise == "clean":
        return y.mean(abs(V) ** 2)
    if noise == "gains":
        stations = sorted(set(y.t1) | set(y.t2))
        ix = {s: i for i, s in enumerate(stations)}
        g = rng.normal(0, 0.05, (len(stations), 48))
        block = np.floor(y.time * 2).astype(int)
        V = V * np.exp(
            g[[ix[s] for s in y.t1], block] + g[[ix[s] for s in y.t2], block]
        )
    z = V + y.sigma * (rng.normal(size=len(V)) + 1j * rng.normal(size=len(V)))
    return y.mean(abs(z) ** 2 - 2 * y.sigma**2)


def recover(source, trial, screen, scales, draws=DRAWS):
    truth = t.basis(source, 224)
    fit = t.basis(trial, 224)
    results = {str(j): {} for j in range(len(TRUTH))}
    for day, key in enumerate((r.TRAIN, r.HOLD)):
        y = r.archive(key)
        T = t.design(y, scales[source], screen / 100, truth)
        D = t.design(y, scales[trial], 1.0, fit)
        library = np.vstack([t.feature(y, D, i) for i in range(len(r.PROFILES))])
        features = np.arcsinh(library / t.FLOOR)
        for j, profile in enumerate(TRUTH):
            V = t.predict(T, r.PROFILES.index(profile[:3]), r.ASYM.index(profile[3:]))
            base = y.mean(abs(V) ** 2)
            for k, mode in enumerate(("clean", "thermal", "gains")):
                rng = np.random.default_rng([1612, day, j, k])
                data = np.array(
                    [fake(y, V, mode, rng) for _ in range(1 if k == 0 else draws)]
                )
                if day == 0:
                    chosen, loss = best(features, np.arcsinh(data / t.FLOOR))
                    results[str(j)][mode] = [
                        dict(index=int(i), train=float(v)) for i, v in zip(chosen, loss)
                    ]
                else:
                    for row, obs in zip(results[str(j)][mode], data):
                        pred = library[row["index"]]
                        row.update(
                            held=float(t.loss(pred, obs).mean()),
                            power_error=float(np.mean((pred - base) ** 2) ** 0.5),
                        )
            report(
                day * len(TRUTH) + j + 1,
                2 * len(TRUTH),
                "emission and day combinations",
            )
    return results


def combine(packets):
    expected = set(product(d.LAWS, d.LAWS, t.SCREENS))
    if (
        len(packets) != len(expected)
        or {(p["source"], p["trial"], p["screen"]) for p, f in packets} != expected
    ):
        raise ValueError("Missing or repeated substitution")
    data = {
        (p["source"], p["trial"], p["screen"]): f["substitution.json"]["results"]
        for p, f in packets
    }
    out = {}
    for (source, trial, screen), result in data.items():
        ref = data[source, source, screen]
        for j in map(str, range(len(TRUTH))):
            for mode in ("clean", "thermal", "gains"):
                rows = result[j][mode]
                baseline = ref[j][mode]
                if len(rows) != (1 if mode == "clean" else DRAWS):
                    raise ValueError("Missing draws")
                e = np.array([u["power_error"] for u in rows])
                delta = np.array(
                    [u["held"] - v["held"] for u, v in zip(rows, baseline)]
                )
                if (
                    trial == source
                    and mode == "clean"
                    and screen == 100
                    and e.max() > 1e-10
                ):
                    raise ValueError("Failed self-recovery")
                out[f"{source}/{trial}/{screen}/{j}/{mode}"] = dict(
                    count=len(rows),
                    within=int((e < 0.01).sum()),
                    better=int((delta < 0).sum()),
                    error=float(np.median(e)),
                    difference=float(np.median(delta)),
                )
    return out


def main(action, *args):
    from rip_queue.parallel_reductions import parents

    if action == "inject":
        packets, hashes = parents("centre-stellar")
        if sorted((p["law"], p["case"]) for p, f in packets) != sorted(
            (x, "primary") for x in d.LAWS
        ):
            raise ValueError("Wrong stellar inputs")
        scales = {p["law"]: f["stellar.json"]["theta"] for p, f in packets}
        source, trial, screen = args
        evidence(
            "substitution",
            dict(results=recover(source, trial, int(screen), scales), inputs=hashes),
        )
    elif action == "score":
        packets, hashes = parents("centre-substitute")
        evidence("ambiguity", dict(results=combine(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
