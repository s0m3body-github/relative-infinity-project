"""Use the published walk controls to test finite messages and common phase."""
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from foundations.local_dynamics.motion_phase import study as s
from . import carry as c

BITS = (8, 12, 16, 20, 24)
PARTS = (1, 8, 64, 256)
CHANNELS = ("ideal", "sign", "quarter")
SHARDS = tuple(range(6))
PHASES = 4
TRIALS = 16
RULES = ("reference", "rounded", "left", "left2", "left4", "right", "paired")
GROUP = np.array([1., 4., 16., 1., 1.])[:, None]
LEFT = np.array([False, False, False, True, False])[:, None]
PANELS = ("1D", "1E", *s.PANELS, "4B")
WIDTHS = s.read("widths.csv")
POSITIONS = s.read("karski.csv")
TEMPORAL = s.read("robens.csv")
LOSS = .077


def start(n, phases, bits, prep):
    # Four signed words per complex two-component site, real and imaginary.
    x = np.zeros((len(phases), 2*n+1, len(RULES), 2, 2))
    z = np.exp(1j*phases[:, None])*np.asarray(prep)/np.linalg.norm(prep)
    x[:, n] = np.stack((z.real, z.imag), axis=2)[:, None]
    x[:, n, 1:] = np.rint(x[:, n, 1:]*2**bits)
    return x


def pulse(x, angle, parts, bits, tally=None):
    a = x.copy()
    t, sine = np.tan(angle/(2*parts)), np.sin(angle/parts)
    limit = 8*2**bits
    # The unrounded block uses the exact total gate.
    negative = bool(np.asarray(angle).flat[0] < 0)
    if np.ndim(angle):
        if angle.shape != x.shape[:2] or np.any((angle < 0) != negative):
            raise ValueError("use a common direction of evolution")
        u, v = np.cos(angle)[..., None], np.sin(angle)[..., None]
        a[:, :, 0, 0] = u*x[:, :, 0, 0]+v*x[:, :, 0, 1]
        a[:, :, 0, 1] = u*x[:, :, 0, 1]-v*x[:, :, 0, 0]
        tc, sc = t[..., None, None], sine[..., None, None]
    else:
        a[:, :, 0] = np.einsum("ij,bsjc->bsic", s.rotation(angle), x[:, :, 0])
        tc, sc = t, sine
    p, q = (a[:, :, 1, i].copy() for i in range(2))
    r, l = (a[:, :, 2:, i].copy() for i in range(2))
    cosine = np.cos(angle/parts)
    if np.ndim(angle):
        cosine, sine = cosine[..., None], sine[..., None]
    for _ in range(parts):
        p, q = np.rint(cosine*p+sine*q), np.rint(cosine*q-sine*p)
        for z in (p, q):
            mask = (z >= limit) | (z < -limit)
            if mask.any():
                if tally is not None:
                    tally[1] += mask.sum()
                z[:] = c.wrap(z, limit)
        calls = iter((negative, False, not negative))
        def rounding(value, coefficient, group):
            inc = c.visible(value, group)*coefficient
            out = np.rint(inc)
            if next(calls):
                out[:, :, -1] = np.rint(2*inc[:, :, -1])-out[:, :, -1]
            return out
        r, l, wraps = c.shear(r, l, tc, sc, GROUP, LEFT, limit, rounding=rounding)
        if tally is not None and not np.isscalar(wraps):
            tally[2:] += wraps.sum(axis=(0, 1, 3))
    a[:, :, 1, 0], a[:, :, 1, 1] = p, q
    a[:, :, 2:, 0], a[:, :, 2:, 1] = r, l
    return a


def shift(x, sign):
    z = np.empty_like(x)
    for spin in (0, 1):
        z[:, :, :, spin] = np.roll(x[:, :, :, spin], sign*(1-2*spin), axis=1)
    return z


def hist(x, bits, axis=None):
    f = x[..., 0]+1j*x[..., 1]
    f[:, :, 1:] /= 2**bits
    if axis is None:
        return (abs(f)**2).sum(axis=-1)
    return abs(f @ (np.conj(axis)/np.linalg.norm(axis)))**2


def dephase(x, kind, prob, rng):
    # Each realization acts identically on every rule and gauge choice.
    if kind == "ideal":
        return x
    batch = TRIALS
    active = rng.random((batch, 1, 1, 1)) < prob
    phase = rng.integers(0, 4, (batch, x.shape[1], 1, 2))
    if kind == "sign":
        phase = 2*(phase % 2)
    phase = np.tile(np.where(active, phase, 0), (len(x)//batch, 1, 1, 1))
    z = (x[..., 0]+1j*x[..., 1])*np.array([1.,1j,-1.,-1j])[phase]
    return np.stack((z.real, z.imag), axis=-1)


def karski(bits, parts, phases, channel, seed, tally=None):
    rng = np.random.default_rng(seed)
    result = {}
    def advance(x, j, inverse=False, prob=LOSS):
        d = (-1)**j
        if inverse:
            x = pulse(shift(x, -d), -np.pi/4, parts, bits, tally)
            return dephase(x, channel, prob, rng)
        x = pulse(x, np.pi/4, parts, bits, tally)
        return shift(dephase(x, channel, prob, rng), d)
    for panel, prep, n in (("1D", (1, 1j), 24), ("1E", (0, 1), 6), ("1G", (1, 1j), 24)):
        if panel == "1G" and channel == "ideal":
            continue
        x = start(n, phases, bits, prep)
        for j in range(n):
            x = advance(x, j, prob=1. if panel == "1G" else LOSS)
            if j == 5:
                snap = x[:, n-6:n+7:2]
                result[panel] = hist(snap, bits)
                if panel == "1D":
                    for name, axis in s.PANELS.items():
                        result[name] = hist(snap, bits, axis)
                    y = x[:, n-12:n+13]
                    for k in reversed(range(6)):
                        y = advance(y, k, True)
                    result["4B"] = hist(y[:, ::2], bits)
            if panel != "1E" and any(int(r["steps"]) == j+1 for r in WIDTHS):
                tag = "width" if panel == "1D" else "wait"
                result[tag+str(j+1)] = hist(x[:, n-j-1:n+j+2], bits)
    return result


def robens(bits, parts, phases, theta, tally=None):
    x = shift(pulse(start(4, phases, bits, (1, 0)), theta/2, parts, bits, tally), -1)
    # Equal ensemble of the two opposite phase signs removes coherence
    # after the first displacement. Also retain the coherent propagation.
    y = x.copy()
    y[:, :, :, 1] *= -1
    z = np.concatenate((x, y))
    for _ in range(3):
        z = shift(pulse(z, theta/2, parts, bits, tally), -1)
    raw = hist(z, bits)
    plus, minus = np.split(raw[:, 5:].sum(axis=1)-raw[:, :5].sum(axis=1), 2)
    return 1+(minus-plus)/2, abs(raw.sum(axis=1)-1).max(axis=0)


def reference(channel):
    loss = 0. if channel == "ideal" else LOSS
    result = {}
    for panel in PANELS+(("1G",) if loss else ()):
        rho = s.evolve(6, s.rotation(np.pi/4), initial=(0, 1) if panel=="1E" else (1, 1j),
                       loss=1. if panel=="1G" else loss, reverse=panel=="4B")
        result[panel] = s.probability(rho, s.PANELS.get(panel))[1::2]
    for r in WIDTHS:
        wait = r["protocol"] == "random"
        if wait and not loss:
            continue
        n = int(r["steps"])
        rho = s.evolve(n, s.rotation(np.pi/4), loss=1. if wait else loss)
        result[("wait" if wait else "width")+str(n)] = s.probability(rho, None)[1:-1]
    return result

def trial(bits, parts, channel, shard):
    angles = (np.arange(PHASES)*len(SHARDS)+shard)*np.pi/(2*PHASES*len(SHARDS))
    phases = np.repeat(angles, 1 if channel == "ideal" else TRIALS)
    tally = np.zeros(len(RULES), dtype=np.int64)
    results = karski(bits, parts, phases, channel, [8777, shard], tally)
    panels = {}
    for key, a in results.items():
        raw = a.reshape(PHASES, -1, a.shape[1], len(RULES))
        diff = raw-raw[..., :1]
        panels[key] = dict(delta=diff.mean(axis=1).tolist(),
                           mc=diff.mean(axis=0).tolist(),
                           raw=raw.mean(axis=(0, 1)).tolist())
    temporal = []
    if channel == "ideal":
        for row in TEMPORAL:
            controls = []
            for direction in (0, -1, 1):
                theta = np.pi*(float(row["angle_pi"])+direction*float(row["angle_sys_pi"]))
                k, err = robens(bits, parts, phases, theta, tally)
                controls.append(dict(k=k.tolist(), norm=err.tolist()))
            temporal.append(controls)
    return dict(key=[bits, parts, channel, shard], panels=panels, phases=angles.tolist(),
                temporal=temporal, wraps=tally.tolist())


def evaluate(batch, ref):
    panels, worst = {}, np.zeros(len(RULES))
    def rms(x):
        return np.sqrt((x*x).mean(axis=0)).tolist()
    for key, standard in ref.items():
        points = [b["panels"][key] for b in batch]
        mc = np.concatenate([p["mc"] for p in points])
        values = standard[:, None]+mc.mean(axis=0)
        se = mc.std(axis=0, ddof=1)/np.sqrt(len(mc))
        raw = np.mean([p["raw"] for p in points], axis=0)
        spread = np.max([np.ptp(p["delta"], axis=0).max(axis=0) for p in points], axis=0)
        if key not in s.PANELS:
            worst = np.maximum(worst, abs(values.sum(axis=0)-1))
        out = dict(spread=spread.tolist(), mc_se=se.tolist(), raw=raw.tolist(),
                   predicted=values.tolist(), minimum=values.min(axis=0).tolist())
        if key in PANELS or key=="1G":
            rows = [r for r in POSITIONS if r["panel"] == key]
            observed = np.array([float(r["observed"]) for r in rows])[:, None]
            errors = values-observed
            out.update(residual=errors.tolist(), rms=rms(errors))
        else:
            # Use positive raw distributions for widths. Keep total separately.
            x = np.arange(len(raw))[:, None]-len(raw)//2
            total = raw.sum(axis=0)
            p = raw/np.where(total>0, total, 1)
            width = np.sqrt((p*(x-(p*x).sum(axis=0))**2).sum(axis=0))
            out.update(raw_width=width.tolist(), raw_norm=total.tolist())
        panels[key] = out
    out = dict(panels=panels, norm=worst.tolist(),
               wraps=np.sum([p["wraps"] for p in batch], axis=0).tolist(),
               spin_rms=rms(np.concatenate([panels[k]["residual"] for k in s.PANELS])))
    if batch[0]["temporal"]:
        rows = []
        for i, measure in enumerate(TEMPORAL):
            data = [p["temporal"][i] for p in batch]
            samples = np.stack([np.concatenate([a[k]["k"] for a in data]) for k in range(3)])
            prediction = samples.mean(axis=1)
            y = float(measure["K"])
            sigma = float(measure["stat_se"])
            np.testing.assert_allclose(prediction[0, 0],
                  1+.5*np.sin(np.pi*float(measure["angle_pi"]))**4, atol=1.e-12)
            rows.append(dict(predicted=prediction.tolist(), residual=(prediction[0]-y).tolist(),
                z=((prediction[0]-y)/sigma).tolist(), spread=np.ptp(samples[0], axis=0).tolist(),
                norm=np.max([[d["norm"] for d in a] for a in data], axis=(0, 1)).tolist()))
        out["temporal"] = rows
    return out


def reduce(packets):
    todo = set(product(BITS, PARTS, CHANNELS, SHARDS))
    groups = {}
    for p, files in packets:
        a = files["walk.json"]
        key = tuple(p[k] for k in ("bits", "parts", "channel", "shard"))
        if key not in todo or key != tuple(a["key"]):
            raise ValueError("unexpected panel")
        todo.remove(key)
        groups.setdefault(key[:3], {})[key[3]] = a
    if todo:
        raise ValueError("incomplete")
    refs = {channel:reference(channel) for channel in CHANNELS}
    rows, summary = {}, {}
    for (bits, parts, channel), group in sorted(groups.items()):
        tag = f"{bits}/{parts}/{channel}"
        result = evaluate([group[s] for s in SHARDS], refs[channel])
        rows[tag] = result
        r = result["panels"]
        summary[tag] = dict(spin=result["spin_rms"], training=r["1D"]["rms"],
                            other=r["1E"]["rms"], inverse=r["4B"]["rms"],
                            return_site=r["4B"]["predicted"][6],
                            common_phase_spread=r["1D"]["spread"],
                            norm=result["norm"], wraps=result["wraps"])
    return dict(rows=rows, summary=summary, observations=POSITIONS, widths=WIDTHS,
                rules=RULES, robens=TEMPORAL, loss=LOSS)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-walk")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        from . import test_walk
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_walk)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("walk controls")
        bits, parts, channel, shard = sys.argv[1:]
        evidence("walk", trial(int(bits), int(parts), channel, int(shard)))
    verdict("diagnostic")
