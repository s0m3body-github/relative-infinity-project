"""Physical switching schedule and a uniform first-order preparation bound."""
import json
from math import pi
import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_legendre

from .receiver_study import FILES, HERE, TAGS, r, run, tests
from .contact import TRANSFERS

SOURCES = FILES+[HERE/f for f in ("receiver_study.py", "readings.json", "switch.md",
                                   "switch-push.json", "test_switch.py")]
RATES = (.25, 1., 4., 16.)
PARTS = ["tests", "integration"]+[f"{name}-{tag}-{n}-{box}" for n, box in r.GRIDS
                                  for tag in TAGS for name in r.CASES]


def window(label, x):
    def uniform(z):
        return np.exp(-.5j*z)*np.sinc(z/(2*pi))
    if label == "linear":
        return uniform(x)
    if label == "cosine":
        return pi/(4j)*(uniform(x-pi)-uniform(x+pi))
    raise ValueError(label)


def integrate(label):
    nodes, weights = roots_legendre(256)
    t = (1+nodes)/2
    x = np.array([0., .000001, .1, pi-1e-8, pi, pi+1e-8, 2*pi, 26., 100.])
    slope = 1. if label == "linear" else pi/2*np.sin(pi*t)
    direct = np.exp(-1j*np.outer(x, t))@(weights*slope/2)
    return float(np.max(abs(window(label, x)-direct)))


def probabilities(energy, waves):
    """Two columns of the detector effect V†V, from the switched Hamiltonian."""
    n = len(waves[0])
    cross = waves[0].T@waves[1]
    eye = np.eye(n)
    gate = pi/4*np.block([[eye, cross], [cross.T, eye]])
    cols = np.zeros((2*n, 2))
    cols[0, 0] = cols[n, 1] = 1.
    systems = [eigh(np.diag(energy)+sign*gate) for sign in (1, -1)]

    def amplitude(t, u):
        def apply(e, v):
            return v@(np.exp(-1j*t*e[:, None])*(v.T@u))
        return (apply(*systems[0])-apply(*systems[1]))/2
    result = amplitude(-1, amplitude(1, cols))
    if abs(result[n, 0]-result[0, 1].conjugate()) > 1e-10 or 2*abs(result[0, 1]) < .95:
        raise ArithmeticError("unresolved receiver effect")
    return result


def measure(name, tag, sites, box):
    old = json.loads((HERE/"readings.json").read_bytes())["results"][f"{name}-{tag}-{sites}-{box}"]
    mode, m = r.CASES[name]
    pair = r.matrices(mode, TRANSFERS[tag], m, sites, box)
    energy, waves = r.solve(pair, 0.)
    effect = probabilities(energy, waves)
    n = len(waves[0])
    gap = energy[n]-energy[0]
    t = pi/(2*gap)
    entries = []
    for j in (0, 1):
        block = slice(j*n, (j+1)*n)
        e = energy[block]
        u = waves[j]
        h = (u[:, 1:].T@(pair[j][1]@u[:, 0]))/(2*(e[1:]+e[0]))
        omega = e[1:]-e[0]
        if omega.min() <= 0:
            raise ArithmeticError("unresolved relative waves")
        transition = effect[block, 1-j][1:]
        if j == 1:
            transition = transition.conjugate()
        entries.append((omega, h/omega*transition/effect[0, 1]))

    def interval(label, ratio):
        response = 0j
        bound = 0.
        for j, (omega, coefficients) in enumerate(entries):
            f = window(label, omega*t*ratio)
            change = f*np.expm1(-1j*omega*t)
            if j == 0:
                change = change.conjugate()
            response += coefficients@change
            bound += np.sum(abs(coefficients)*abs(f))
        return dict(ratio=ratio, ramp=ratio*t, bias=float(-2*response.imag/(t*gap)),
                    bound=float(4*bound/(t*gap)))

    tested = {label: [interval(label, ratio) for ratio in RATES] for label in ("linear", "cosine")}
    step = interval("linear", 0.)
    stat = old["prediction"]["beat"]
    sudden = stat+step["bias"]
    flags = []
    if abs(sudden-old["analytic"]) >= 1e-7:
        flags.append("step")
    if any(abs(x["bias"]) > x["bound"]+1e-12 for seq in tested.values() for x in seq):
        flags.append("bound")
    if tested["cosine"][-1]["bound"] >= 1e-5:
        flags.append("duration")
    return dict(name=name, tag=tag, n=sites, periods=box, duration=t, fringe=float(2*abs(effect[0, 1])),
                min_frequency=[float(v.min()) for v, _ in entries],
                weights=[float(np.sum(abs(v))) for _, v in entries],
                stationary=stat, bias=step["bias"], bound=step["bound"], sudden=sudden,
                earlier=old["analytic"], **tested, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_switch")
    if part == "integration":
        errors = [integrate(s) for s in ("linear", "cosine")]
        return dict(errors=errors, flags=["window"] if max(errors) >= 1e-10 else [])
    name, tag, n, box = part.split("-")
    return measure(name, tag, int(n), int(box))


def review(rows):
    samples = {k: v for k, v in rows.items() if k not in ("tests", "integration")}
    stats = {}
    for label in ("linear", "cosine"):
        series = []
        for i, ratio in enumerate(RATES):
            items = {k: s[label][i] for k, s in samples.items()}
            key = max(items, key=lambda k: items[k]["bound"])
            series.append(dict(ratio=ratio, largest=items[key]["bound"], case=key,
                               worst=max(abs(x["bias"]) for x in items.values()),
                               missed=sum(x["bound"] >= 1e-5 for x in items.values())))
        stats[label] = series
    return dict(count=len(samples), **stats, step=max(abs(s["bias"]) for s in samples.values()),
                reconstruction=max(abs(s["sudden"]-s["earlier"]) for s in samples.values()),
                flags=[])


if __name__ == "__main__":
    run("interval-switch", PARTS, SOURCES, evaluate, review)
