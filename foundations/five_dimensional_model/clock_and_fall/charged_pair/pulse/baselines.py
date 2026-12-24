"""One physical pulse, two timing baselines for inference and two unseen clocks."""

import numpy as np
from scipy.signal import correlate
from rip_queue.progress import report
from . import modes, solve, review

SITES = (1.5, 1.75, 1.625, 1.875)
RADII = np.sqrt(2.0) * np.asarray(SITES)
SPEEDS = (0.8, 0.9, 0.95, 1.0)
NOISE = (0.0, 0.005, 0.01, 0.025)
CONDITIONS = ("constant", "drift", "gain", "swapped", "new-delay", "gradient", "joint")
MATERIAL = dict(
    rigid=("supported", 0),
    free=("unsupported", 0),
    drive=("driven", 0),
    field=("flexible", 0),
    opposed=("flexible", -1),
    aligned=("flexible", 1),
)
DRAWS = 32
DELAY = np.arange(-2048, 2049) / 32768.0
OFFSET = np.arange(-1280, 1281) / 32768.0


def continuum(t, q, u, a, p, v, mode):
    orig = modes.prediction(t, q, u, a, p, v, mode)
    fields = [orig["axial"], orig["clock"]]
    for r in RADII:
        dr, tt = solve.kernel(t, r, a, p, 1.0, q, False)
        fields.append(solve.G * (-dr / r - tt) / 2)
        d = solve.kernel(t, r, a, p, v, q, False)[0]
        if mode != "unsupported":
            d -= solve.kernel(t, r, 1.0, p, v, q, False)[0]
        if mode == "flexible":
            d += (
                solve.kernel(t, r, modes.SHELL, p, v, u, False)[0]
                - solve.kernel(t, r, 1.0, p, v, u, False)[0]
            )
        fields.append(solve.B * d / np.sqrt(2.0))
    return np.asarray(fields)


def acquire(t, fields, sigma, noise, offsets, b, condition):
    # All channel timestamps share the same unit. The reference station defines zero.
    stop = np.searchsorted(t, 3.875, side="right")
    times = t[:stop]
    values = np.asarray(fields)
    out = np.empty((10, stop))
    for k, y in enumerate(values):
        source = times
        gain = 1.0
        if k >= 2:
            i = k // 2 - 1
            lag = b
            if condition == "swapped" and i >= 2:
                lag = -b
            if condition == "new-delay" and i >= 2:
                lag += 1 / 128
            if condition == "gradient":
                lag += (RADII[i] - 2) * 0.05
            if condition == "joint":
                lag += (-1) ** i / 256
            drift = 0.003 * (-1) ** i if condition in ("drift", "joint") else 0.0
            gain = 1 + 0.02 * (-1) ** i if condition in ("gain", "joint") else 1.0
            source = (times - offsets[i] - (k % 2) * lag) / (1 + drift)
        if source[-1] > t[-1]:
            raise ValueError("Receiver requested an unknown future value")
        trace = gain * np.interp(source, t, y, left=0.0)
        out[k] = trace + sigma * review.peak(trace) * noise[k, :stop]
        out[k, 0] = 0.0
    return times, out[0], out[1], out[2::2], out[3::2]


def cost(x, y, lag):
    """Normalized squared residual at arbitrary nonnegative fractional sample lags."""
    n = len(x)
    lo = np.floor(lag).astype(int)
    if lo.min() < 0 or lo.max() + 1 >= n or x[0] != 0:
        raise ValueError("Delay outside record or unknown initial condition")
    frac = lag - lo
    energy = np.cumsum(x * x)[::-1]
    cross = correlate(y, x, mode="full", method="fft")[n - 1 :]
    yy = y @ y
    if yy <= 0:
        raise ValueError("Uninformative receiver")
    err = energy + yy - 2 * cross
    # Squared distance to a linear interpolation of two adjacent delayed records.
    correction = np.cumsum(np.diff(x, prepend=0.0) ** 2)[::-1]
    return np.maximum(
        0.0,
        ((1 - frac) * err[lo] + frac * err[lo + 1] - frac * (1 - frac) * correction[lo])
        / yy,
    )


def electric(t, near, targets):
    h = 2 * near
    w = np.exp(t / 2)
    u = review.integral(t, w * h) / w
    H, U = review.integral(t, h), review.integral(t, u)
    offsets = []
    for r, x in zip(RADII, targets):
        stencil = -h + (0.5 + 1 / r) * H + (1 / r**2 - 0.5 / r - 0.25) * U
        obs = 2 * r * review.integral(t, x)
        loss = cost(stencil, obs, (r - 2 + OFFSET) / t[1])
        offsets.append(float(OFFSET[np.argmin(loss)]))
    return offsets


def clock_templates(t, near, v):
    w = np.exp(v * t / 2)
    phase = review.integral(t, w * near) / w
    return [np.sqrt(2.0) / r * (near + v * (1 / r - 0.5) * phase) for r in RADII]


def infer(t, axial, clock, far_e, far_c):
    offsets = electric(t, axial, far_e)
    fits = []
    for v in SPEEDS:
        templates = clock_templates(t, clock, v)
        losses = [
            cost(
                templates[i], far_c[i], ((RADII[i] - 2) / v + offsets[i] + DELAY) / t[1]
            )
            for i in range(2)
        ]
        both = losses[0] + losses[1]
        k = int(np.argmin(both))
        fits.append(
            (
                float(both[k]),
                float(DELAY[k]),
                float(both[len(DELAY) // 2]),
                float(losses[0][len(DELAY) // 2]),
            )
        )
    index = int(np.argmin([row[0] for row in fits]))
    speed = SPEEDS[index]
    delay = fits[index][1]
    held = []
    signed = []
    for i, template in enumerate(clock_templates(t, clock, speed)[2:], 2):
        lag = (RADII[i] - 2) / speed + offsets[i] + delay
        delta = np.interp(t - lag, t, template, left=0.0) - far_c[i]
        held.append(float(np.linalg.norm(delta) / np.linalg.norm(far_c[i])))
        signed.append(float(delta[np.argmax(abs(delta))] / review.peak(far_c[i])))
    return dict(
        speed=speed,
        delay=delay,
        held=held,
        signed=signed,
        offsets=offsets,
        costs=[r[0] for r in fits],
        fixed=SPEEDS[np.argmin([r[2] for r in fits])],
        first=SPEEDS[np.argmin([r[3] for r in fits])],
    )


def simulate(n, material, radius, power, frequency, speed, temporal=2, draws=DRAWS):
    mode, eta = MATERIAL[material]
    steps = n * temporal
    total = steps + draws * len(CONDITIONS) * len(NOISE)

    def progress(step, count, unit):
        report(step, total, "field steps and receiver trials")

    progress(0, 0, "")
    w = modes.run(
        n,
        radius,
        power,
        frequency,
        speed,
        mode,
        temporal,
        "fourth",
        5.0,
        eta,
        sites=SITES,
        progress=progress,
    )
    traces = w["traces"]
    series = np.asarray(
        [traces["axial"], traces["clock"], *(x for pair in w["sites"] for x in pair)]
    )
    t = np.linspace(0, 4, steps + 1)
    ref = continuum(
        t, np.array(traces["q"]), np.array(traces["u"]), radius, power, speed, mode
    )
    w["relative_network"] = (
        np.max(abs(series - ref), axis=1) / np.max(abs(ref), axis=1)
    ).tolist()
    seed = [
        151226,
        list(MATERIAL).index(material),
        int(radius * 10000),
        power,
        frequency,
        int(speed * 100),
    ]
    rng = np.random.default_rng(seed)
    scores = {f"{condition}/{sigma}": [] for condition in CONDITIONS for sigma in NOISE}
    for j in range(draws):
        offsets = rng.uniform(-1 / 32, 1 / 32, 4)
        b = rng.uniform(-1 / 32, 1 / 32)
        # Match noise at common times on all three resolutions.
        noise = rng.normal(size=(10, 3073))[:, :: 3072 // steps]
        for condition in CONDITIONS:
            for sigma in NOISE:
                obs = acquire(t, series, sigma, noise, offsets, b, condition)
                r = infer(*obs)
                r.update(true_delay=b, true_offsets=offsets.tolist())
                scores[f"{condition}/{sigma}"].append(r)
        progress(steps + (j + 1) * len(scores), total, "")
    w.update(scores=scores, seed=seed)
    return w
