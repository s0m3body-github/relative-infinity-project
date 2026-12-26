"""From a held source leg to both receiving insertions, without fitting a rate."""
import json
from pathlib import Path
import numpy as np
from .. import neutral as n, poles
from ..source_study import scan
from .certificate import MASSES

ARCHIVE = Path(__file__).parents[1]/"records"/"source.json"


def catalogue(count):
    if count in (1, 2):
        return n.catalogue(count == 2)
    if count != 3:
        raise ValueError("use one, two or three charged fields")
    old = n.catalogue(True)
    particles = np.array([*map(float, MASSES), poles.B, poles.B])
    contact = np.zeros((5, 5))
    contact[:3, 3:] = old.strengths
    contact[3:, :3] = old.strengths[:, None]
    legs = [(i, j) for i in range(3) for j in (3, 4)]
    masses = np.sqrt([poles.root(contact[i, j], particles[i], particles[j]) for i, j in legs])
    return n.Catalogue(particles, old.strengths, contact, legs, masses)


def ratio(masses, shifts):
    m, n = masses
    u, v = shifts
    if n <= m or u+v == 0:
        raise ValueError("no resolved clock or no mean shift")
    return (v-u)/(n-m)*(m+n)/(u+v)


def ratios(masses, matrix):
    return [[ratio(masses[i:i+2], row[i:i+2]) for i in range(0, len(masses), 2)]
            for row in matrix]


def fields(c, tuned):
    """Rows are sources. Columns are squared-mass slopes in species order."""
    k = np.array([0.])
    if tuned:
        a, b = n.channels(c, n.bubble(c.particles, 0.))
        info = n.critical(c)
        exchange = n.numerator(c, a, b, info["factor"])/info["slope"]
    else:
        exchange = n.direct(c, k)[0]
    return -n.vertices(c, k, n.parameters)[0]@exchange


def limits(count=2):
    c = catalogue(count)
    # Use archived raw potentials for the original catalogues. Build the new one afresh.
    if count < 3:
        raw = json.loads(ARCHIVE.read_bytes())["results"][f"scan-{count}"]
    else:
        raw = scan(c)
    info = raw["tuned"]
    m = np.array(raw["masses"])
    u = -np.outer(m, m)*info["residue"]
    expected = ratios(m, u)
    g = n.vertices(c, np.array([0.]), n.parameters)[0]
    critical, regular = fields(c, True), fields(c, False)
    f = np.array(raw["forward"])
    errors = dict(pole=np.max(abs(critical@g.T-u)), regular=np.max(abs(regular@g.T-f)),
                  mass=np.max(abs(m-c.masses)))
    history = []
    for k, v, w in zip(raw["momentum"], raw["control"]["V"], raw["candidate"]["V"]):
        z = k*k*np.array(v)
        r = ratios(m, z)
        history.append(dict(k=k, ratios=r, ratio_error=np.max(abs(np.subtract(r, expected))),
                            difference_error=np.max(abs((z-u)[:, 1::2]-(z-u)[:, ::2])),
                            coefficient_error=np.max(abs(z-u)),
                            regular_max=k*k*np.max(np.abs(w))))
    flags = list(raw["flags"])
    if max(errors.values()) > 1e-9 or history[-1]["ratio_error"] >= .001:
        flags.append("static limit")
    if count == 2 and (abs(info["spread"]-.613) > .001 or
                       np.max(abs(np.subtract(expected, [-15.00816609, -35.29405945]))) > 1e-6):
        flags.append("original source")
    if count == 3 and np.max(abs(np.subtract(expected, [-15.15046, -35.59824, -171.48889]))) > .0001:
        flags.append("extended source")
    if not (raw["margins"]["static"] > .5 and 0 < raw["margins"]["pole"] < .4
            and info["beyond"] < 0 and u.max() < 0 and f.max() < 0):
        flags.append("range or sign")
    return dict(masses=m.tolist(), margins=raw["margins"], factor=info["factor"],
                spread=info["spread"], beyond=info["beyond"], slopes=critical.tolist(),
                U=u.tolist(), ratios=expected, forward=f.tolist(), regular=ratios(m, f),
                regular_slopes=regular.tolist(), errors=errors, history=history, flags=flags)


def separated():
    """Compare the two static level shifts with the force on the same pair."""
    rows = json.loads(ARCHIVE.read_bytes())["results"]
    m = rows["scan-2"]["masses"]
    fine = rows["static-2-2560-0.5"]
    def read(record):
        return np.array([ratios(m, v) for v in record["energy"]])
    d = read(fine)
    changes = {key: np.max(abs(read(rows["static-2-"+key])-d))
               for key in ("1280-0.5", "2560-1")}
    force = np.array(fine["right"])
    return dict(distances=fine["distances"], shifts=fine["energy"], right=fine["right"],
                ratios=d.tolist(), refinements=changes,
                flags=[] if force.max() < 0 and max(changes.values()) < .01 else ["folded"])
