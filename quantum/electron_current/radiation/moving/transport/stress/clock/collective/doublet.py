"""Constrain the environment of the internal levels, including its kinetic cost."""
import json
from pathlib import Path
import numpy as np
from . import internal, medium
from ..response import source

TAGS = ("free", "mass", "strength", "both")
ETAS = {"base": .01, "half": .005, "small": .001, "tiny": .0001}
GEOMETRY = (*((r, 0) for r in medium.RADII), *medium.SHELLS)
PARENT = Path(__file__).with_name("medium.json")


def basis(n, tag):
    if tag not in TAGS:
        raise ValueError(tag)
    unit = np.eye(n+4)
    cols = list(unit[:n])
    for i, label in ((n, "mass"), (n+2, "strength")):
        if tag in (label, "both"):
            cols.append((unit[i]+unit[i+1])/np.sqrt(2))
        else:
            cols.extend(unit[i:i+2])
    return np.array(cols).T


def system(n, g, strengths, tag):
    # Independently build a weighted incidence matrix, then restrict its columns.
    e = np.eye(n+4)
    rows = [np.sqrt(g*strengths[j])*(e[k]-e[n+2+j])
            for i in range(n) for j in (0, 1) for k in (i, n+j)]
    u = basis(n, tag)
    _, freq, vt = np.linalg.svd(np.array(rows)@u, full_matrices=True)
    freq = np.pad(freq, (0, u.shape[1]-len(freq)))
    freq[abs(freq) < 1e-12] = 0.
    if np.count_nonzero(freq == 0) != 1:
        raise ValueError("unresolved common coordinate")
    return freq, u@vt.T


def shifts(masses, potential, force):
    def worst(x):
        return np.max(abs(x-1))
    mean = (potential[:, ::2]+potential[:, 1::2])/(masses[::2]+masses[1::2])
    beat = (potential[:, 1::2]-potential[:, ::2])/(masses[1::2]-masses[::2])
    ratio = beat/mean
    mix = (beat[1::2]+beat[::2])/(mean[1::2]+mean[::2])
    index = np.unravel_index(abs(ratio-1).argmax(), ratio.shape)
    return dict(beat=worst(beat/masses[:, None]), mean=worst(mean/masses[:, None]),
                force=worst(force/np.outer(masses, masses)), ratio=worst(ratio),
                mixed=worst(mix), worst=[int(i) for i in index], value=ratio[index],
                positive=bool(force.min() > 0), reciprocal=np.max(abs(force-force.T)))


def independent(n, local, g, zero, masses, direction):
    h = 2e-4/max(1., np.max(abs(direction)))
    def solve(t):
        model = internal.Ladder(n, "medium", local, zero+t*direction)
        return model.energies(g, independent=True)
    a, b, d, e = samples = np.array([solve(t) for t in (-h, h, -h/2, h/2)])
    rates = (4*(e-d)/h-(b-a)/(2*h))/3
    return dict(samples=samples.tolist(), step=h, field=direction.tolist(),
                ratios=[source.ratio(masses[i:i+2], rates[i:i+2]) for i in range(0, 2*n, 2)])


def trial(kind, n, case, grid):
    base = medium.preparation(n, kind)
    g = base["g"]
    zero = np.zeros(n+4)
    zero[-2:] = .5*np.log((1+ETAS[case]*np.array([1., -1.]))/np.array([1.01, .99]))
    local = kind == "local"
    model = internal.Ladder(n, grid, local, zero)
    data = [model.state(i, j, g) for i, j in model.c.legs]
    masses = np.array([x[0] for x in data])
    charges = np.array([x[1] for x in data])
    flags, variants = [], {}
    parent, check, replay = 0., 0., []
    archive = json.loads(PARENT.read_bytes())["results"][f"{kind}-{n}-locked"] if case == "base" else {}
    for tag in TAGS:
        gaps, modes = system(n, g, model.lam, tag)
        rotated = charges@modes
        def green(weights):
            return (n+4)*(rotated*weights)@rotated.T
        common = green(gaps == 0)
        residue = np.max(abs(common/np.outer(masses, masses)-1))
        if residue >= 1e-6:
            flags.append("pole-"+tag)
        samples = {}
        for r, a in GEOMETRY:
            weight = medium.radial(gaps, r, a)
            pot = green(weight)
            force = green(weight*(1+gaps*r))
            result = shifts(masses, pot, force)
            if result["reciprocal"] >= 1e-8:
                flags.append("reciprocal-"+tag)
            if r in (10, 30, 100) and (r, a) in ((10, 2), (30, 8), (100, 8)):
                result.update(energy=pot.tolist(), radial=force.tolist())
            samples[f"{r}-{a}"] = result
            if tag == "free" and archive:
                old = archive["shells"][f"{r}-{a}"] if a else archive["samples"][str(r)]
                parent = max(parent, np.max(abs(force-np.array(old["force"]))/np.outer(masses, masses)))
            if tag == "both" and (r, a) == (30, 8):
                if max(result["force"], result["ratio"]) >= .01:
                    flags.append("thirty")
                if case == "base" and grid == "fine":
                    for i in range(2*n):
                        field = -(n+4)*modes@(weight*rotated[i])
                        record = independent(n, local, g, zero, masses, field)
                        expected = [source.ratio(masses[j:j+2], pot[i, j:j+2]) for j in range(0, 2*n, 2)]
                        check = max(check, np.max(abs(np.subtract(record["ratios"], expected))))
                        replay.append(record)
        variants[tag] = dict(gaps=gaps.tolist(), residue=residue, samples=samples)
    if parent >= 1e-7 or check >= .001:
        flags.append("replay")
    return dict(kind=kind, count=n, conversion=ETAS[case], grid=grid, g=g, masses=masses.tolist(),
                charges=charges.tolist(), parent=parent, check=check, replay=replay,
                variants=variants, flags=flags)
