"""Evaluate the five-parameter projected timing likelihood at the earlier epoch."""

import json
from pathlib import Path
import sys
import numpy as np
from . import eccentric as e, epochs, singha

PROFILES = json.loads(Path(__file__).with_name("profiles.json").read_bytes())
STEPS = 513
LIMIT = 11.070497693516351


def stat(v, profile):
    r = v - np.array(profile["center"])
    return np.sum((r @ np.linalg.inv(profile["cov"])) * r, axis=1)


def early(q):
    # The initial spin phase is carried back with the same predicted precession.
    i, delta, phi = np.radians(
        [
            q["inclination"],
            q["delta"],
            q["phase"]
            - q["spin"] * (e.EPOCHS["middle"] - e.EPOCHS["reference"]) / 365.25,
        ]
    )
    ci, cd, si = np.cos(i), np.cos(delta), np.sin(i)
    cl = cd * ci - np.sin(delta) * si * np.cos(phi)
    P, ec, *_ = e.records.orbit("j1757")
    eps = -(cl * ci - cd) / (
        si**2 * (1 - cl**2) * e.NU * 86400 * P[0] * np.sqrt(1 - ec[0] ** 2)
    )
    return q["theta"] - eps * 1e6


def score(q):
    t, g = q["observed"], q["gamma"]
    keep = (
        (abs(t - 5) <= 4.6)
        & (abs(g - 3593.1) <= 6.6)
        & (abs(q["h3"] - 4.97) <= 0.24)
        & (singha.classify(t, g) > 0)
    )
    prior = -1 - STEPS + (STEPS - 1) // 4
    if abs(q["zeta"][prior] - 0.905) > 1e-12:
        raise ValueError("missing prior calibration")
    old = early(q)
    result = {}
    for dist in (8.5, 13.85):
        rate = q["decay"] + epochs.sky()[0, round(20 * dist)]
        new = keep & (abs(rate + 5282) <= 4)
        v = np.stack([g, old, q["zeta"], q["h3"], rate], axis=1)
        w = np.stack([g, q["zeta"], q["h3"], rate], axis=1) + old[:, None] * np.array(
            PROFILES["main"]["bias"]
        )
        z = (w - [3587.2, 0.905, 5.10, -5294]) / [1.5, 0.009, 0.18, 5]
        printed = (np.max(abs(z), axis=1) <= 2) & (abs(old) < 24)
        naive = abs(g - 3587.2) <= 3
        tests = {k: stat(v, p) for k, p in PROFILES.items()}
        pass5 = new & (tests["main"] <= LIMIT)
        both = pass5 & printed
        stable = both & np.all(np.array(list(tests.values())) <= LIMIT, axis=0)

        def record(j):
            return dict(
                earlier=v[j].tolist(),
                printed=w[j].tolist(),
                z=z[j].tolist(),
                later_theta=float(t[j]),
                later=bool(new[j]),
                both=bool(both[j]),
                stable=bool(stable[j]),
                scores={k: float(u[j]) for k, u in tests.items()},
            )

        result[str(dist)] = dict(
            counts={
                k: int(mask[:-1].sum())
                for k, mask in zip(
                    ("later", "naive", "profile", "both", "stable", "old_rates"),
                    (
                        new,
                        new & naive,
                        pass5,
                        both,
                        stable,
                        both & (abs(rate + 5294) <= 10),
                    ),
                )
            },
            prior=record(prior),
            central=record(-1),
            first=record(np.flatnonzero(both)[0]) if both.any() else None,
        )
    return result


def packet(law, shape, radius):
    return epochs.packet(law, shape, radius, steps=STEPS, scorer=score)


def reduce(packets):
    todo = set(e.stars.GRID)
    cells = {}
    for p, files in packets:
        key = tuple(p[k] for k in ("law", "shape", "radius"))
        r = files["archive.json"]
        if (
            key not in todo
            or list(key) != r["key"]
            or r["size"] != 32768
            or r["steps"] != STEPS
            or set(r["models"]) != set(epochs.KEYS)
        ):
            raise ValueError("input")
        todo.remove(key)
        cells[key] = r
    if todo:
        raise ValueError("missing stars")
    summaries = {}
    for name in epochs.KEYS:
        summaries[name] = {}
        for dist in ("8.5", "13.85"):
            rows = [cells[k]["models"][name][dist] for k in e.stars.GRID]
            sums = {k: sum(r["counts"][k] for r in rows) for k in rows[0]["counts"]}
            stars = {k: sum(r["counts"][k] > 0 for r in rows) for k in sums}
            fixed = {
                k: {v: sum(r[k][v] for r in rows) for v in ("later", "both", "stable")}
                for k in ("prior", "central")
            }
            summaries[name][dist] = dict(
                counts=sums,
                stars=stars,
                fixed=fixed,
                example=cells["stress", "smooth", 120]["models"][name][dist],
            )
    return dict(models=summaries)


def main():
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "trial":
        evidence("archive", packet(args[0], args[1], int(args[2])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("action-archive")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
