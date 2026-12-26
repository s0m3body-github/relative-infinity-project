"""Frozen source diagnostics and static interaction between separated packet centres."""
from pathlib import Path
from math import pi
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .neutral import (bubble, catalogue, margins, vertices, critical, parameters, block,
                      derivative_error, direct, kernel, interaction)
from .poles import obstruction

HERE = Path(__file__).parent
FILES = [HERE.parent/"rule.py", *(HERE/f for f in (
    "poles.py", "neutral.py", "test_source.py", "protocol.md", "source-protocol.md",
    "forecast-push.json"))]
SIZES = (640, 1280, 2560)
PITCH = (2, 1, .5)
PARTS = ["tests", "pair", "scan-1", "scan-2"] + [
    f"static-{n}-{l}-{h}" for n in (1, 2) for l in SIZES for h in PITCH]


def check_pair():
    r = obstruction()
    targets = dict(strength=.3671453272, Pi0=.3677260003, K0=2.3559910836,
                   critical=2.7194160851, multiplier=7.4069200492)
    flags = [k for k, x in targets.items() if abs(r[k]-x) >= 1e-8]
    if not r["below"] > 0 > r["above"]:
        flags.append("pole")
    if np.max(abs(np.array(r["ratios"])-[1.005188176, 1.001300413, 1.000325315])) >= 1e-8:
        flags.append("free")
    return dict(r, flags=flags)


def scan(c):
    k = .2*2.**-np.arange(14)
    zero = np.r_[k, 0.]
    info, tuned = margins(c), critical(c)
    loops = bubble(c.particles, zero[:, None])
    root = np.sqrt(loops)
    metric = np.eye(len(c.particles))-root[:, :, None]*c.contact*root[:, None, :]
    floor = np.linalg.eigvalsh(metric)[:, 0]
    g, g2 = vertices(c, zero), vertices(c, zero, parameters)
    edge = np.max(abs(g[g != 0]/g2[g != 0]-1))
    derivative = derivative_error(c)
    w = direct(c, zero)
    solve = np.max(abs(w/block(c, zero)-1))
    potential = kernel(g, w)
    symmetry = np.max(abs(potential-potential.transpose(0, 2, 1)))
    tuned_v = kernel(g[:-1], direct(c, k, tuned["factor"]))
    tuned_solve = np.max(abs(tuned_v/kernel(g[:-1], block(c, k, tuned["factor"]))-1))
    masses = np.outer(c.masses, c.masses)
    def measures(v):
        ratio = v[1:]/v[:-1]
        normalized = -k[:, None, None]**2*v/masses
        return dict(V=v.tolist(), ratio=ratio.tolist(), residue=normalized.tolist())
    candidate, control = measures(potential[:-1]), measures(tuned_v)
    tail = np.array(candidate["ratio"][-1])
    limit = np.array(control["residue"][-1])
    residue_error = np.max(abs(limit/tuned["residue"]-1))
    light = (k[:-1]**2+1e-8)/(k[1:]**2+1e-8)
    massless = k[:-1]**2/k[1:]**2
    checks = {
        "stable": floor.min() > .5 and abs(floor[-1]-info["static"]) < 1e-10,
        "pole": 0 < info["pole"] < 2*min(c.particles) and info["residual"] < 1e-10,
        "legs": max(edge, derivative) < 1e-7,
        "matrix": solve < 1e-7 and tuned_solve < .001 and symmetry < 1e-10,
        "sign": potential[-1].max() < 0,
        "short": np.max(abs(tail-1)) < .0001 and
                 np.all(np.diff(candidate["residue"], axis=0) < 0),
        "critical": np.max(abs(np.array(control["ratio"][-1])-4)) < .001
                    and residue_error < .001 and tuned["beyond"] < 0,
        "imitation": light[0] > 3.99 and light[-1] < 1.2 and np.all(massless == 4)}
    return dict(masses=c.masses.tolist(), momentum=k.tolist(), margins=info, floor=floor.tolist(),
                edge=edge, derivative=derivative, matrix=solve, symmetry=symmetry,
                forward=potential[-1].tolist(), candidate=candidate, control=control, tuned=tuned,
                residue_error=residue_error, tuned_solve=tuned_solve,
                universal=bool(tuned["spread"] <= .01),
                imitation=light.tolist(), massless=massless.tolist(),
                flags=[key for key, ok in checks.items() if not ok])


def static(c, length, pitch):
    count = round(length/pitch)
    k = 2*pi*np.arange(count//2+1)/length
    weights = 2*np.exp(-(4*k)**2)/length
    weights[[0, -1]] /= 2
    potential = interaction(c, k)
    distances = [16., 32., 64., 96.]
    phase = np.outer(distances, k)
    energy = np.einsum("dk,kij->dij", weights*np.cos(phase), potential)
    forces = [np.einsum("dk,kij->dij", weights*k*np.sin(s*phase), values)
              for s, values in ((1, potential), (-1, potential.transpose(0, 2, 1)))]
    balance = np.max(abs(forces[0]+forces[1]))
    flags = []
    if balance >= 1e-10 or energy[0].max() >= 0:
        flags.append("reciprocal")
    if (abs(energy[-1]/energy[0]) > .01).any():
        flags.append("tail")
    return dict(length=length, pitch=pitch, distances=distances, energy=energy.tolist(),
                right=forces[0].tolist(), left=forces[1].tolist(), balance=balance, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_source")
    if part == "pair":
        return check_pair()
    mode, n, *sizes = part.split("-")
    c = catalogue(n == "2")
    if mode == "scan":
        return scan(c)
    return static(c, int(sizes[0]), float(sizes[1]))


def review(rows):
    audits, flags = {}, []
    for n in (1, 2):
        scan = rows[f"scan-{n}"]
        ref = rows[f"static-{n}-2560-0.5"]
        def difference(l, h):
            r = rows[f"static-{n}-{l}-{h}"]
            return max(np.max(abs(np.array(r[k])-ref[k])) for k in ("energy", "right", "left"))
        # Vary length and pitch independently at both fine values of the other setting.
        refinement = max(difference(l, h) for l in SIZES[1:] for h in PITCH[1:])
        if refinement >= 1e-8:
            flags.append("grid-"+str(n))
        def span(x):
            return [np.min(x), np.max(x)]
        audits[str(n)] = dict(masses=scan["masses"], margins=scan["margins"],
                              ratio=span(scan["candidate"]["ratio"][-1]),
                              critical=span(scan["control"]["ratio"][-1]),
                              tuned=scan["tuned"]["factor"], spread=scan["tuned"]["spread"],
                              universal=scan["universal"], refinement=refinement,
                              energy=[span(x) for x in ref["energy"]],
                              force=[span(x) for x in ref["right"]])
    return dict(models=audits, flags=flags)


if __name__ == "__main__":
    run("bound-source", PARTS, FILES, evaluate, review)
