"""An explicitly retarded brightness perturbation on the spherical S2 exterior."""

from itertools import product
import sys
import numpy as np
from scipy.special import roots_legendre, j0, j1
from scipy.optimize import brentq
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from ..motion import radio as m

r, t, d = m.r, m.t, m.t.d
RADII = (6, 7, 8, 9, 10, 12, 14, 16, 20, 24)
SCALES = {
    "nominal": (0, 0),
    "near": (-34, -34),
    "far": (34, 34),
    "fast": (-34, 0),
    "slow": (34, 0),
}
CONTROLS = ("stationary", "retarded", "prompt")


def rule(n):
    z, w = roots_legendre(n)
    v = np.polynomial.legendre.legvander(z, n)
    # Integrals of the Lagrange basis from the inner endpoint to each node.
    integrals = np.column_stack([z + 1, v[:, 2:] - v[:, :-2]])
    return (z + 1) / 2, w / 2, (integrals @ v[:, :n].T) * (w / 4)


def omega(law, R):
    rc = d.critical(law)[0]
    u = brentq(lambda x: d.local(law, x)[1] / x - R, 1.0e-6, 1 / rc, xtol=1.0e-14)
    f, _, a, b = d.local(law, u)
    return f / R * np.sqrt(u * a / (1 - u * b))


def exterior(b, rmax, law, n):
    # u=rmax/r, removing the common radial propagation to infinity.
    x, w = roots_legendre(n)
    u = 1 - ((x + 1) / 2) ** 2
    du = (x + 1) * w / 2
    f, h, *_ = d.local(law, u / rmax)
    index = h / f
    y = b[:, None] / (rmax * index)
    mu = np.sqrt(1 - (u * y) ** 2)
    return (y / mu) @ du, (index * y * y * rmax / (mu * (1 + mu))) @ du


def segments(law, n):
    rc, bc = d.critical(law)

    def optical(x):
        f, h, *_ = d.local(law, 1 / x)
        return x * h / f

    limit = 48.0
    width = optical(limit) - bc
    x, w, _ = rule(n)
    b = np.r_[bc * (1 - x * x), bc + width * x * x]
    area = b * np.r_[2 * bc * x * w, 2 * width * x * w]
    lower, upper = np.full(n, rc), np.full(n, limit)
    for _ in range(56):
        mid = (lower + upper) / 2
        test = optical(mid) < b[n:]
        lower, upper = np.where(test, mid, lower), np.where(test, upper, mid)
    start = np.r_[np.full(2 * n, rc), upper]
    end = np.r_[np.full(n, 0.7 * rc), np.full(2 * n, limit)]
    x, w, P = rule(n // 2)
    span = np.log(end / start)[:, None]
    radius = start[:, None] * np.exp(span * x * x)
    f, h, *_ = d.local(law, 1 / radius)
    R = radius * h
    impact = np.r_[b[:n], b][:, None]
    mu2 = 1 - (impact * f / R) ** 2
    if mu2.min() < -1e-12:
        raise ArithmeticError("forbidden path")
    length = 2 * abs(span) * x * radius / np.sqrt(np.maximum(mu2, 1.0e-16))
    phi, time = exterior(b, limit, law, n)

    def accumulate(integrand, outer):
        prefix = integrand @ P.T
        whole = integrand @ w
        entry = outer + whole[n:]
        return np.vstack(
            (
                entry[:n, None] + prefix[:n],
                entry[:, None] - prefix[n:],
                entry[n:, None] + prefix[2 * n :],
            )
        )

    angles = accumulate(length * impact * f / (radius * R), phi)
    delays = accumulate(length * h / f, time)
    path = length * w * h * np.exp(-((R / 25) ** 4))
    profile = np.stack(
        [
            path * f ** (3 + slope) * np.exp(-0.5 * (np.log(R / peak) / width) ** 2)
            for peak, width, slope in r.PROFILES
        ]
    )
    profile *= np.r_[area[:n], area][None, :, None]

    def merge(y):
        return np.column_stack((y[:, :n] + y[:, n : 2 * n], 2 * y[:, 2 * n :]))

    mono = merge(profile.sum(axis=2))
    total = mono.sum(axis=1)
    return dict(
        b=b,
        mono=mono / total[:, None],
        profile=profile / total[:, None, None],
        times=delays,
        angles=angles,
        local=R / f,
        n=n,
    )


def harmonic(s, frequency, delayed):
    n = s["n"]
    speed = abs(frequency) * s["local"]
    # Set the modulation to zero before a crest would have to move faster than light.
    window = np.clip((1 - speed) * 5, 0.0, 1.0)
    factor = np.sin(s["angles"]) * np.exp(1j * frequency * s["times"] * int(delayed))
    w = s["profile"]
    direct = np.einsum("hij,ij->hi", w, window * factor[: 3 * n])
    far = np.einsum("hij,ij->hi", w[:, 2 * n :], window[2 * n :] * factor[3 * n :])
    return np.column_stack(
        (direct[:, :n] + direct[:, n : 2 * n], direct[:, 2 * n :] + far)
    )


def raylib(law, n):
    s = segments(law, n)
    k = np.linspace(0, 3.0, 16 * n + 1)
    arg = np.outer(s["b"], k)
    return s, k, s["mono"] @ j0(arg), j1(arg)


def observing(y, theta, screen, k, mono):
    arg = np.hypot(y.u, y.v) * (2 * np.pi * r.RAD * theta)
    if arg.max() > k[-1]:
        raise ValueError("outside transform")
    blur = r.screen(y, screen)
    return dict(
        x=arg,
        blur=blur,
        phi=np.arctan2(y.v, y.u),
        constant=np.stack([np.interp(arg, k, row) * blur for row in mono]),
    )


def rays(design, k, lib):
    return np.stack([np.interp(design["x"], k, row) * design["blur"] for row in lib])


def basis(y, design, b, rate, day):
    phase = design["phi"] - rate * (y.time + day * 24) * 3600
    q = b * np.exp(1j * phase)
    return q.real, q.imag


CANDIDATES = [r.ASYM[j] for j in m.c.CANON]
A, B = np.array(CANDIDATES).T
AX, AY = A * np.cos(np.deg2rad(B)), A * np.sin(np.deg2rad(B))


def trial(y, design, power, u, v, rotating):
    # Mean squared visibility for every phase and profile, including zero amplitude.
    uu, vv, uv = (y.mean(x) for x in (u * u, v * v, u * v))
    winner = None
    for j, (cx, cy) in enumerate(zip(AX, AY)):
        if rotating and A[j] == 0:
            continue
        values = power + cx * cx * uu + cy * cy * vv + 2 * cx * cy * uv
        losses = t.loss(values, y.observed).mean(axis=-1)
        h = int(losses.argmin())
        choice = (float(losses[h]), h, j)
        if winner is None or choice < winner:
            winner = choice
    return winner


def predict(y, design, k, b, choice, day):
    h, j = choice["profile"], choice["index"]
    u, v = basis(y, design, rays(design, k, b[None, :])[0], choice["rate"], day)
    return design["constant"][h] - 1j * choice.get("sign", 1) * (AX[j] * u + AY[j] * v)


def forecast(law, case, n, scale, screen):
    state = t.stellar(law, case)
    dm, da = SCALES[scale]
    theta = state["theta"] * (1 + da / 1000)
    seconds = (
        state["orbit"][0]
        * 1.0e6
        * d.fit.SOLAR_GM
        / d.C**3
        * d.fit.YEAR
        * (1 + dm / 1000)
    )
    s, k, mono, hankel = raylib(law, n)
    y = r.archive(r.TRAIN)
    cal = m.calibration(y)
    design = observing(y, theta, screen / 100, k, mono)
    power = y.mean(design["constant"] ** 2)
    trials = []
    selected = {}
    maps = {}
    # Save the best power fit at every radius and in both senses.
    for i, radius in enumerate((0, *RADII)):
        freq = omega(law, radius) if radius else 0.0
        for mode in ("retarded", "prompt") if radius else ("stationary",):
            B = harmonic(s, freq, mode == "retarded") @ hankel
            if (abs(B) > 1.00001).any():
                raise ArithmeticError("brightness normalization")
            b = rays(design, k, B)
            for sign in [1, -1] if radius else [1]:
                rate = freq * sign / seconds
                u, v = basis(y, design, b if sign > 0 else b.conj(), rate, 0)
                loss, h, j = trial(y, design, power, u, v, bool(radius))
                pick = dict(
                    mode=mode,
                    radius=radius,
                    frequency=float(sign * freq),
                    rate=rate,
                    period_s=float(2 * np.pi / abs(rate)) if rate else None,
                    power=loss,
                    profile=h,
                    index=j,
                    orientation=CANDIDATES[j],
                )
                trials.append(pick.copy())
                if mode not in selected or loss < selected[mode]["power"]:
                    selected[mode] = pick
                    maps[mode] = B[h].copy() if sign > 0 else B[h].conj()
        report(i + 1, len(RADII) + 1, "pattern radii")
    for mode in CONTROLS:
        z = predict(y, design, k, maps[mode], selected[mode], 0)
        check = float(t.loss(y.mean(abs(z) ** 2), y.observed).mean())
        if abs(check - selected[mode]["power"]) > 1.0e-10:
            raise ArithmeticError("changed power")
        loss = m.score(y, z, cal, False)
        selected[mode].update(
            sign=1 if loss["day"] <= loss["opposite"] else -1, training=loss
        )
    ref = selected["retarded"]
    selected["drop_delay"] = dict(ref)
    maps["drop_delay"] = harmonic(s, ref["frequency"], False)[ref["profile"]] @ hankel
    ablated = predict(y, design, k, maps["drop_delay"], selected["drop_delay"], 0)
    selected["drop_delay"].update(
        power=float(t.loss(y.mean(abs(ablated) ** 2), y.observed).mean()),
        training=m.score(y, ablated, cal, False),
    )
    tables = {}
    for key in m.DAYS:
        target = r.archive(key)
        next_design = observing(target, theta, screen / 100, k, mono)
        tables[key] = {}
        for mode, p in selected.items():
            z = predict(target, next_design, k, maps[mode], p, 1)
            outcome = m.score(target, z, cal, False)
            tables[key][mode] = dict(
                outcome,
                power=float(t.loss(target.mean(abs(z) ** 2), target.observed).mean()),
            )
    return dict(
        parameters=dict(law=law, case=case, n=n, scale=scale, screen=screen),
        theta=theta,
        seconds=seconds,
        selected=selected,
        tables=tables,
        trials=trials,
    )


def reduce(packets):
    fields = ("law", "case", "n", "scale", "screen")
    expected = set(product(m.LAWS, t.CASES, m.c.LEVELS, SCALES, t.SCREENS))
    results = {}
    for p, f in packets:
        a = f["pattern.json"]
        key = tuple(p[k] for k in fields)
        if p != a["parameters"]:
            raise ValueError("settings")
        expected.remove(key)
        results[key] = a
    if expected:
        raise ValueError("incomplete")
    paired = []
    for key, a in sorted(results.items()):
        z = dict(
            a["parameters"],
            choice={
                k: [x["radius"], x["rate"], x["profile"], x["index"], x["sign"]]
                for k, x in a["selected"].items()
            },
            tables={},
        )
        for day, x in a["tables"].items():
            ref = results[("gr", *key[1:])]["tables"][day]
            if len({v["n"] for v in x.values()}) != 1:
                raise ValueError("different coverage")
            z["tables"][day] = {
                h: [
                    y["day"],
                    y["power"],
                    y["day"] - ref[h]["day"],
                    y["power"] - ref[h]["power"],
                    y["day"] - y["opposite"],
                ]
                for h, y in x.items()
            }
        paired.append(z)
    return dict(
        nominal={l: results[(l, "primary", 224, "nominal", 100)] for l in m.LAWS},
        paired=paired,
        columns=[
            "closure",
            "power",
            "closure_minus_gr",
            "power_minus_gr",
            "closure_minus_opposite",
        ],
    )


def main(action, *args):
    if action == "forecast":
        evidence("pattern", forecast(*args[:2], int(args[2]), args[3], int(args[4])))
    elif action == "score":
        packets, hashes = parents("transfer-pattern")
        evidence("comparison", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
