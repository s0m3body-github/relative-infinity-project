"""Early S2 state -> emissivity fit on April 6 -> reserved interferometric observations."""

import sys
import numpy as np
from itertools import product
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from .. import joint
from . import dynamics as d, radio as r

CASES = ("primary", "correlated", "frame-0")
LEVELS = (112, 224)
OFFSETS = (-34, 0, 34)
SCREENS = (85, 100, 115)
NOMINAL = (224, 0, 100)
FLOOR = 0.01


def stellar(law, case):
    a = joint.configuration(case)
    p, c, pred, _, chi = d.solve(a, law)
    return dict(
        law=law,
        case=case,
        theta=d.angular(p),
        orbit=p.tolist(),
        frame=c.tolist(),
        signed=(pred - joint.observed(a)).tolist(),
        chi=chi,
    )


def basis(law, n):
    b, w = r.brightness(law, n)
    k = np.linspace(0, 3.0, 16 * n + 1)
    return k, r.transform(b, w, k)


def design(y, theta, screen, lib):
    k, (v0, v1) = lib
    rho = np.hypot(y.u, y.v)
    arg = rho * (2 * np.pi * r.RAD * theta)
    if arg.max() > k[-1]:
        raise ValueError("Uncovered baseline")
    scatter = r.screen(y, screen)
    a, b = [
        np.stack([np.interp(arg, k, row) * scatter for row in src]) for src in (v0, v1)
    ]
    phi = np.arctan2(y.v, y.u)
    angles = np.array([amp * np.cos(phi - np.deg2rad(angle)) for amp, angle in r.ASYM])
    return a, b, angles


def predict(D, profile, asym):
    a, b, angles = D
    return a[profile] - 1j * b[profile] * angles[asym]


def feature(y, D, profile):
    a, b, angles = D
    return y.mean(a[profile] ** 2 + (b[profile] * angles) ** 2)


def loss(p, obs):
    return (np.arcsinh(p / FLOOR) - np.arcsinh(obs / FLOOR)) ** 2


def choice(i, j, z):
    return dict(
        profile=int(i),
        asym=int(j),
        emission=r.PROFILES[i],
        modulation=r.ASYM[j],
        loss=float(z),
    )


def choose(y, D, obs):
    costs = np.array(
        [loss(feature(y, D, i), obs).mean(axis=-1) for i in range(len(r.PROFILES))]
    )
    i, j = np.unravel_index(costs.argmin(), costs.shape)
    k = costs[:, 0].argmin()
    return dict(full=choice(i, j, costs[i, j]), round=choice(k, 0, costs[k, 0]))


def evaluate(y, V, full):
    P = y.mean(abs(V) ** 2)
    delta = P - y.observed
    err = loss(P, y.observed)
    i, j, k = r.triples(y)
    triple = V[i] * V[j] * V[k].conj() - y.z[i] * y.z[j] * y.z[k].conj()
    if not len(i):
        raise ValueError("No complete closure triangles")
    out = dict(
        loss=float(np.mean(err)),
        bins=len(err),
        raw=len(V),
        count=len(i),
        power_rms=float(np.mean(delta**2) ** 0.5),
        power_bias=float(np.mean(delta)),
        closure_rms=float(np.mean(abs(triple) ** 2) ** 0.5),
    )
    if full:
        out.update(
            signed=delta.tolist(),
            loss_per_bin=err.tolist(),
            closure_real=triple.real.tolist(),
            closure_imag=triple.imag.tolist(),
        )
    return out


def forecast(state, n, offset, screen):
    law = state["law"]
    theta = state["theta"] * (1 + offset / 1000)
    lib = basis(law, n)
    # The only data available during emission selection are April 6, low-band HOPS.
    y = r.archive(r.TRAIN)
    best = choose(y, design(y, theta, screen / 100, lib), y.observed)
    scores = {}
    for i, key in enumerate(r.INDEX):
        y = r.archive(key)
        D = design(y, theta, screen / 100, lib)
        scores[key] = {
            name: evaluate(
                y,
                predict(D, v["profile"], v["asym"]),
                (n, offset, screen) == NOMINAL and state["case"] == "primary",
            )
            for name, v in best.items()
        }
        report(i + 1, len(r.INDEX), "visibility records by day, band and pipeline")
    return dict(
        state=state,
        theta=theta,
        n=n,
        offset=offset,
        screen=screen,
        chosen=best,
        scores=scores,
    )


def panel(law, case, packets):
    expected = set(product(LEVELS, OFFSETS, SCREENS))
    if (
        len(packets) != len(expected)
        or {(p["n"], p["offset"], p["screen"]) for p, f in packets} != expected
    ):
        raise ValueError("Incomplete optical controls")
    rows = {}
    for p, f in packets:
        a = f["radio.json"]
        if any(a[k] != p[k] for k in ("n", "offset", "screen")) or any(
            p[k] != v or a["state"][k] != v for k, v in [("law", law), ("case", case)]
        ):
            raise ValueError("Mismatched radio result")
        if set(a["scores"]) != set(r.INDEX):
            raise ValueError("Incomplete observations")
        rows[p["n"], p["offset"], p["screen"]] = a
    main = rows[NOMINAL]
    if any(v["state"] != main["state"] for v in rows.values()):
        raise ValueError("Changed early orbit")
    controls = []
    for off, scr in product(OFFSETS, SCREENS):
        a, b = [rows[n, off, scr] for n in LEVELS]
        for kind in ("round", "full"):
            chosen = [v["chosen"][kind] for v in (a, b)]
            controls.append(
                dict(
                    offset=off,
                    screen=scr,
                    shape=kind,
                    same=all(chosen[0][k] == chosen[1][k] for k in ("profile", "asym")),
                    chosen=chosen,
                    held=[v["scores"][r.HOLD][kind]["loss"] for v in (a, b)],
                )
            )
    return dict(law=law, case=case, nominal=main, controls=controls)


def combine(packets):
    if len(packets) != len(d.LAWS) * len(CASES) or {
        (p["law"], p["case"]) for p, f in packets
    } != set(product(d.LAWS, CASES)):
        raise ValueError("Missing stellar or optical model")
    panels = {}
    for p, f in packets:
        a = f["comparison.json"]
        if any(a[k] != v for k, v in p.items()):
            raise ValueError("Wrong panel")
        panels[p["law"], p["case"]] = a
    report = {}
    for (law, case), panel_data in panels.items():
        a = panel_data["nominal"]
        reports = {}
        for shape in ("full", "round"):
            scores = {
                key: {k: v for k, v in x[shape].items() if not isinstance(v, list)}
                for key, x in a["scores"].items()
            }
            deltas = []
            ref = panels["gr", case]
            for x, y in zip(panel_data["controls"], ref["controls"]):
                if x["shape"] != shape:
                    continue
                deltas.append(
                    dict(
                        offset=x["offset"],
                        screen=x["screen"],
                        stable=x["same"] and y["same"],
                        loss_minus_GR=x["held"][1] - y["held"][1],
                        coarse_minus_GR=x["held"][0] - y["held"][0],
                    )
                )
            reports[shape] = dict(
                scores=scores, chosen=a["chosen"][shape], sensitivity=deltas
            )
            if case == "primary":
                blocks = {}
                y = ref["nominal"]["scores"][r.HOLD][shape]
                delta = np.subtract(
                    a["scores"][r.HOLD][shape]["loss_per_bin"], y["loss_per_bin"]
                )
                for key, v in zip(r.archive(r.HOLD).labels, delta):
                    blocks.setdefault(int(key.split("/")[0]) // 6, []).append(v)
                reports[shape]["half_hour_mean_difference"] = {
                    str(k): float(np.mean(z)) for k, z in blocks.items()
                }
        report[law + "/" + case] = dict(angular=a["theta"], branches=reports)
    return report


def main(action, *args):
    from rip_queue.parallel_reductions import parents

    if action == "stellar":
        evidence("stellar", stellar(*args))
    elif action == "rays":
        law, case, n, off, scr = args
        packets, hashes = parents("centre-stellar")
        if len(packets) != 1 or packets[0][0] != dict(law=law, case=case):
            raise ValueError("Wrong calibration")
        out = forecast(packets[0][1]["stellar.json"], int(n), int(off), int(scr))
        evidence("radio", dict(out, inputs=hashes))
    elif action == "panel":
        packets, hashes = parents("centre-rays")
        evidence("comparison", dict(panel(*args, packets), inputs=hashes))
    elif action == "score":
        packets, hashes = parents("centre-transfer-panel")
        evidence("transfer", dict(results=combine(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
