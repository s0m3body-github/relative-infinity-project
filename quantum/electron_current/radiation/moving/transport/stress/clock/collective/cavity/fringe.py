"""First-order internal wave response at the fixed point detector."""
from math import pi
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh, solve
from .. import internal
from . import cavity as c, recoil

GRIDS = ("medium", "fine", "wide")
WINDOWS = recoil.WINDOWS
TIMES = (0, 2, 47, 64, 111)


def fold(matrix):
    n = len(matrix)//2
    return matrix[n:, n:]+matrix[n:, n-1::-1]


def squared(ladder, i, j, strength):
    d, w, u, v = ladder.free(i, j, 0.)
    kernel = strength*ladder.lam[j-3]/(1-strength**2*ladder.a*ladder.b)
    return fold(np.diag(d)-np.outer(w, w)*kernel)


def state(ladder, i, j, strength, perturb):
    """Use the inverse of the diagonally scaled matrix for near-threshold accuracy."""
    flat = squared(ladder, i, j, strength)
    scale = np.sqrt(np.diag(flat))
    z = 1/np.outer(scale, scale)
    inverse = solve(flat*z, np.eye(len(scale)), assume_a="pos")*z
    vals, waves = eigh(inverse, driver="evd")
    energy, waves = 1/np.sqrt(vals[::-1]), waves[:, ::-1].copy()
    if waves[:, 0].sum() < 0:
        waves[:, 0] *= -1
    ground = waves[:, 0]
    d, w, u, v = ladder.free(i, j, 0.)
    den = 1-strength**2*ladder.a*ladder.b
    interaction = np.outer(w, w)*(strength*ladder.lam[j-3]/den)
    h2 = []
    for f in range(7):
        du = ladder.m[i]**2/u if f == i else np.zeros_like(u)
        dv = ladder.m[j]**2/v if f == j else np.zeros_like(v)
        dw = -.5*(du/u**2+dv/v**2)/(1/u+1/v)
        if f < 5:
            mass = ladder.m[f]
            derivative = -(ladder.bubbles[f]+1/(4*pi*mass**2))/(1+(ladder.k/(2*mass))**2)
            correction = derivative*(ladder.b if f < 3 else ladder.a*ladder.lam[f-3]**2)
        else:
            correction = 4*ladder.a*ladder.lam[f-5]**2*ladder.bubbles[f-2]
        ratio = (2. if f == j+2 else 0.)+strength**2*correction/den
        change = np.diag(2*(u+v)*(du+dv))-interaction*(np.add.outer(dw, dw)+ratio)
        h2.append(fold(change)@ground)
    direction, plus, minus = perturb
    difference = (squared(plus, i, j, strength)-squared(minus, i, j, strength))@ground/2e-5
    error = np.linalg.norm(difference-np.array(h2).T@direction)
    response = (waves.T@np.array(h2).T)/(energy+energy[0])[:, None]
    return dict(u=waves, e=energy, h=response, derivative=error)


def system(kind, i, grid):
    mat = c.material(kind, "free", 0)
    direction = np.array([-.31, .45, .27, .61, -.9, .8, -.37])
    ladder, p, m = [internal.Ladder(3, grid, kind == "local", t*direction) for t in (0., 1e-5, -1e-5)]
    return [state(ladder, i, j, mat["g"], (direction, p, m)) for j in (3, 4)]


def axis(pair):
    delta = pair[1]["u"][:, 0]-pair[0]["u"][:, 0]
    return delta/np.linalg.norm(delta)


def reflect(v, a):
    return v if a is None else v-2*a*(a@v)


def moments(z):
    """Integrals of s^j exp[-iz(1-s)] on a unit interval, j = 0 to 3."""
    result = np.zeros((4, len(z)), complex)
    near = abs(z) < 1.
    large = 1j*z[~near]
    result[0, ~near] = -np.expm1(-large)/large
    for j in range(4):
        if j:
            result[j, ~near] = (1-j*result[j-1, ~near])/large
        term = np.full(np.sum(near), 1./(j+1), complex)
        result[j, near] = term
        for k in range(1, 21):
            term *= -1j*z[near]/(k+j+1)
            result[j, near] += term
    return result


def convolve(signal, rate, omega, h):
    """Propagate every relative mode exactly between knots of the cubic interpolant."""
    coefficients = CubicSpline(np.arange(len(signal)), signal).c[::-1]
    drive = sum((p@h.T)*v for p, v in zip(coefficients, moments(omega/rate)))
    step = np.exp(-1j*omega/rate)
    y = np.zeros(len(omega), complex)
    result = {0: y}
    for i, d in enumerate(drive, 1):
        y = y*step-1j*d/rate
        if i % rate == 0 and i//rate in TIMES:
            result[i//rate] = y
    return result


def analytic(omega, amplitude, frequency):
    def integral(t, offset):
        z = (omega+offset)*t
        return t*np.exp(1j*offset*t-.5j*z)*np.sinc(z/(2*pi))
    if frequency is None:
        return {t: -1j*amplitude*integral(t, 0.) for t in TIMES}
    return {t: -.5*amplitude*(integral(t, frequency)-integral(t, -frequency)) for t in TIMES}


def record(z, dz, phi, gate="active"):
    if gate in ("blank", "identity"):
        return [[float(gate == "identity")]*4, [0.]*4]
    factors = np.exp(-1j*phi)*1j**np.arange(4)
    return [(.5+.5*(z*factors).real).tolist(), (.5*(dz*factors).real).tolist()]


def phase(bits):
    def phasor(a, b, d, e):
        return complex(a-d, b-e)
    a, b = [phasor(*p) for p in bits]
    if abs(a) < .9:
        raise ValueError("unresolved")
    return (b/a).imag


def gates(pair, kind, i, grid):
    return dict(ordinary=None, matched=axis(pair), transferred=axis(system(kind, (i+1) % 3, grid)))


def read(pair, responses, rotations, keep):
    gap = pair[1]["e"][0]-pair[0]["e"][0]
    lower, upper = [s["u"][:, 0] for s in pair]
    diagonal = {t: (responses[1][t][0]-responses[0][t][0]).imag for t in TIMES}
    output = dict(diagonal=[(diagonal[t+dt]-diagonal[t])/(dt*gap) for t, dt in WINDOWS])
    records = {}
    excited = []
    for t in TIMES:
        excited.append([np.linalg.norm(r[t][1:]) for r in responses])
    for name, a in rotations.items():
        changes, bits = {}, {}
        right = reflect(upper, a)
        overlap = lower@right
        for t in TIMES:
            d, e = [s["u"]@r[t] for s, r in zip(pair, responses)]
            cross = np.vdot(d, right)+lower@reflect(e, a)
            obs = record(overlap, cross, gap*t)
            changes[t] = phase(obs)
            if keep:
                bits[str(t)] = obs
        output[name] = [(changes[t]-changes[t+dt])/(dt*gap) for t, dt in WINDOWS]
        if keep:
            records[name] = bits
    return dict(values=output, records=records, excited=excited)


def controls(pair, rotations):
    samples = {}
    for branch in ("sudden", "multiplier", "frozen"):
        states = []
        for s in pair:
            if branch == "multiplier":
                axis_h = np.zeros(len(s["e"]))
                axis_h[0] = -s["e"][0]
            else:
                axis_h = -s["h"][:, :5 if branch == "frozen" else 7].sum(axis=1)
            states.append(analytic(s["e"]-s["e"][0], axis_h, None))
        samples[branch] = read(pair, states, rotations, True)
    return samples


def deviation(record, key):
    values = record["values"]
    return max(abs(np.subtract(values[key], values["diagonal"])))


def control(pair, kind, i, grid):
    samples = controls(pair, gates(pair, kind, i, grid))
    multiplier = max(deviation(samples["multiplier"], gate) for gate in ("ordinary", "matched", "transferred"))
    error = max(deviation(z, "matched") for z in samples.values())
    flags = []
    if max(error, multiplier) > 1e-5:
        flags.append("control")
    return dict(samples=samples, multiplier=multiplier, matched=error, ordinary=deviation(samples["sudden"], "ordinary"),
                transferred=deviation(samples["sudden"], "transferred"), flags=flags)


def receiver(pair, rotations, material, parent, j, i, grid):
    rad = recoil.RADII[j]
    scale = c.GAIN*material["mass"]*parent["amplitude"]/recoil.A**2
    mix = -7*c.GAIN/rad*(material["u"]*material["c"][parent["held"]])/scale
    history = np.array(parent["field"])[:, j, :]@mix.T
    gap = pair[1]["e"][0]-pair[0]["e"][0]
    results = {}
    for rate in (4, 8):
        modes = [convolve(history[::8//rate], rate, s["e"]-s["e"][0], s["h"]) for s in pair]
        results[str(rate)] = read(pair, modes, rotations, rate == 8)
    if parent["mode"] == "prepared":
        ref = json.loads((recoil.HERE/"zeros.json").read_bytes())["results"][parent["parent"]]
        shape = np.array(ref["signed"])[:, j+1]*parent["launch"]/ref["root"]
        drive = mix@shape
        modes = [analytic(s["e"]-s["e"][0], s["h"]@drive, ref["root"]) for s in pair]
        results["exact"] = read(pair, modes, rotations, False)
    def discrepancy(row):
        return max(max(abs(np.subtract(row["values"][label], results["8"]["values"][label])))
                   for label in row["values"])
    values = results["8"]["values"]
    previous = [w["readings"][j]["beat"][i] for w in parent["windows"]]
    return dict(radius=rad, scale=scale, results=results, time=discrepancy(results["4"]),
                analytic=discrepancy(results["exact"]) if "exact" in results else None,
                parent=max(abs(np.subtract(previous, values["diagonal"]))),
                matched=deviation(results["8"], "matched"), ordinary=deviation(results["8"], "ordinary"),
                transferred=deviation(results["8"], "transferred"), gap=gap)


def trial(kind, variant, held, mode, i, grid):
    pair = system(kind, i, grid)
    m = c.material(kind, variant if mode != "control" else "free", held)
    rows = []
    for j, s in enumerate(pair):
        rows.append(dict(mass=s["e"][0], flat=m["m"][2*i+j], derivative=s["derivative"],
                         response=s["h"][0].tolist(), parent=m["q"][2*i+j].tolist()))
    flags = []
    if max(r["derivative"] for r in rows) >= 1e-6:
        flags.append("derivative")
    info = dict(kind=kind, receiver=i, grid=grid, mode=mode, poles=rows)
    if mode == "control":
        raw = control(pair, kind, i, grid)
        raw["flags"].extend(flags)
        return dict(**info, **raw)
    parent = f"{kind}-{variant}-{held}-{mode}-32"
    source = json.loads((recoil.HERE/"motion.json").read_bytes())["results"][parent]
    axes = gates(pair, kind, i, grid)
    fields = [receiver(pair, axes, m, source, j, i, grid) for j in (0, 1)]
    if max(r["matched"] for r in fields) > 1e-5:
        flags.append("matched")
    return dict(**info, variant=variant, held=held, parent=parent, fields=fields, flags=flags)
