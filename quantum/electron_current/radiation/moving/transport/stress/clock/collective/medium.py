"""Classical fields for ratios of microscopic energy scales, sourced by the poles."""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from . import internal
from .. import poles
from ..response import source

ARCHIVE = Path(__file__).with_name("internal.json")
TYPES = ("local", "internal")
GRAPHS = ("locked", "unequal", "cut", "pin", "frozen")
RADII = (1, 3, 10, 30, 100)
SHELLS = tuple((r, a) for a in (2, 8) for r in RADII if r > 2*a)


@lru_cache(None)
def preparation(n, kind):
    if kind not in TYPES:
        raise ValueError(kind)
    rows = json.loads(ARCHIVE.read_bytes())["results"]
    row = rows[f"{'rest' if kind == 'internal' else 'local'}-{n}-fine"]
    if row["flags"] or row["count"] != n or row["grid"] != "fine":
        raise ValueError("unresolved parent")
    return row


def matrix(sample, variant):
    """The stiffness of the common coordinate is one after the overall 1/N."""
    n = sample["count"]
    d = n+4
    if variant not in GRAPHS:
        raise ValueError(variant)
    h = np.zeros((d, d))
    lam = source.catalogue(n).strengths
    for i in range(n):
        for j in range(2):
            for f in (i, n+j):
                if variant == "cut" and f == 0:
                    continue
                edge = np.zeros(d)
                edge[f], edge[n+2+j] = 1., -1.
                factor = 1. if variant != "unequal" else (.5, 1., 2.)[(i+2*j+f) % 3]
                h += factor*sample["g"]*lam[j]*np.outer(edge, edge)
    if variant == "pin":
        h[-1, -1] += sample["g"]*poles.base()
    return h


def modes(sample, variant):
    h = matrix(sample, variant)
    s, u = np.linalg.eigh(h)
    if min(s) < -1e-11:
        raise ValueError("negative squared frequency")
    s[abs(s) < 1e-12] = 0.
    q = np.array(sample["charges"])
    if variant == "frozen":
        q[:, -2:] = 0.
    return np.sqrt(s), u, q


def free_components(h):
    """A pinned connected component has no freely translating coordinate."""
    unseen = set(range(len(h)))
    free = 0
    while unseen:
        todo, pinned = [unseen.pop()], False
        while todo:
            i = todo.pop()
            pinned |= bool(h[i].sum() > 1e-12)
            for j in np.flatnonzero(h[i] < 0):
                if j in unseen:
                    unseen.remove(j)
                    todo.append(j)
        free += int(not pinned)
    return free


def radial(gaps, r, a=0, force=False):
    if r <= 2*a:
        raise ValueError("shells overlap")
    x = gaps*r
    y = gaps*a
    size = np.divide(np.sinh(y), y, out=np.ones_like(y), where=y != 0)
    return np.exp(-x)*size**2*(1+x if force else 1.)


def integrate(gaps, r, a):
    """Rotate the second integration axis to the first point on the source."""
    t, w = np.polynomial.legendre.leggauss(48)
    z = np.sqrt(r*r+a*a+2*r*a*t)[:, None]
    d = np.sqrt(z*z+a*a+2*z*a*t)
    return np.array([r/4*w@(np.exp(-mu*d)/d)@w for mu in gaps])


def summarize(pot, force, masses):
    norm = np.outer(masses, masses)
    means = (pot[:, ::2]+pot[:, 1::2])/(norm[:, ::2]+norm[:, 1::2])
    beats = (pot[:, 1::2]-pot[:, ::2])/(norm[:, 1::2]-norm[:, ::2])
    which = np.unravel_index(abs(beats-1).argmax(), beats.shape)
    resolved = np.min(abs(means)) > 1e-10
    return dict(mean_error=np.max(abs(means-1)), beat_error=np.max(abs(beats-1)),
                force_error=np.max(abs(force/norm-1)), resolved=bool(resolved),
                ratio_error=np.max(abs(beats/means-1)) if resolved else None,
                worst_beat=[int(index) for index in which], attractive=bool(np.all(force > 0)),
                potential=pot.tolist(), force=force.tolist())


def scan(sample, variant):
    gaps, u, q = modes(sample, variant)
    masses = np.array(sample["masses"])
    d = len(gaps)
    c = q@u
    def green(weight):
        return d*(c*weight)@c.T
    zero = gaps == 0
    pole = green(zero)
    residue = pole/np.outer(masses, masses)
    pole_error = np.max(abs(residue-1))
    # Also solve the static momentum equation directly, away from the pole.
    h = matrix(sample, variant)
    resolvent = max(np.max(abs(green(1/(k*k+gaps**2))-
                                  d*q@np.linalg.solve(h+k*k*np.eye(d), q.T)))
                    for k in (.125, .5, 1.))
    samples, shells, closure, reciprocal, quadrature = {}, {}, 0., 0., 0.
    for r, radius in (*((r, 0) for r in RADII), *SHELLS):
        potential = green(radial(gaps, r, radius))
        force = green(radial(gaps, r, radius, True))
        def energy(x):
            return -green(radial(gaps, x, radius))/x
        a = r*1e-4
        def diff(t):
            return r*r*(energy(r+t)-energy(r-t))/(2*t)
        closure = max(closure, np.max(abs((4*diff(a/2)-diff(a))/3-force)))
        reciprocal = max(reciprocal, np.max(abs(potential-potential.T)),
                         np.max(abs(force-force.T)))
        result = summarize(potential, force, masses)
        if radius:
            trial = integrate(gaps, r, radius)
            quadrature = max(quadrature, np.max(abs(potential-green(trial))))
            shells[f"{r}-{radius}"] = result
        else:
            samples[str(r)] = result
    size = int(zero.sum())
    flags = []
    components = free_components(h)
    if size != components or size != {"pin": 0, "cut": 3 if sample["count"] == 1 else 2}.get(variant, 1):
        flags.append("nullity")
    if max(closure, reciprocal, resolvent) > 1e-7 or quadrature >= 1e-10:
        flags.append("green")
    if variant in ("locked", "unequal"):
        for last in (samples["100"], shells["100-2"], shells["100-8"]):
            if (pole_error >= 1e-6 or not last["resolved"] or not last["attractive"] or
                    max(last[k] for k in ("ratio_error", "mean_error", "force_error", "beat_error")) >= .01):
                flags.append("long-range")
        if shells["30-8"]["beat_error"] <= samples["30"]["beat_error"]:
            flags.append("support")
    elif pole_error <= .01:
        flags.append("adverse")
    return dict(gaps=gaps.tolist(), nullity=size, variant=variant, residue=residue.tolist(),
                pole_error=pole_error, samples=samples, force_error=closure, reciprocal=reciprocal,
                resolvent_error=resolvent, free_components=components, shells=shells,
                quadrature=quadrature, flags=flags)


def probe(sample, held):
    """Check both ends of a sourced gradient against independent signed solves."""
    n, g = sample["count"], sample["g"]
    gaps, u, q = modes(sample, "locked")
    cases, flags = [], []
    for r, a_shell in ((10, 2), (30, 8), (100, 8)):
        # Direction per positive 1/(4 pi r), including a negative potential.
        field = -len(gaps)*u@(radial(gaps, r, a_shell)*(u.T@q[held]))
        # Rescale the step, never the material derivatives.
        h = 2e-4/max(1., np.max(abs(field)))
        def value(t):
            model = internal.Ladder(n, "medium", sample["local"], t*field)
            return model.energies(g, independent=True)
        a, b, d, e = samples = np.array([value(t) for t in (-h, h, -h/2, h/2)])
        actual = (4*(e-d)/h-(b-a)/(2*h))/3
        expected = q@field
        error = np.max(abs(actual-expected))
        ratios = [source.ratio(sample["masses"][i:i+2], actual[i:i+2]) for i in range(0, 2*n, 2)]
        if error >= 1e-6 or (r == 100 and np.max(abs(np.array(ratios)-1)) >= .01):
            flags.append(f"field-{r}")
        cases.append(dict(radius=r, size=a_shell, h=h, field=field.tolist(), samples=samples.tolist(),
                          predicted=expected.tolist(), read=actual.tolist(), error=error, ratios=ratios))
    return dict(count=n, held=held, local=sample["local"], cases=cases,
                error=max(c["error"] for c in cases), flags=flags)
