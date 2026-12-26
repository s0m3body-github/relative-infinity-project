"""Two-copy comparison using constituent beamsplitters and output parity."""
from math import cos, pi
import numpy as np
from ..cavity import fringe as f

BALANCED = (pi/4, pi/4)
ANGLES = dict(joint=BALANCED, tilted=(pi/4+.05, pi/4-.05),
              neutral=(0., pi/4), charged=(pi/4, 0.), blocked=(0., 0.))
PHASES = 1j**np.arange(4)


def contributions(a, b, da, db, offset):
    """The folded basis represents two orthogonal signed momentum modes per bin."""
    def norm(z, dz):
        return np.array([abs(z)**2, 2*(z.conj()*dz).real])
    def weights(z, dz):
        return norm(z, dz).sum(axis=1)
    A, B = weights(a, da), weights(b, db)
    charged = np.array([A[0]@B[0], A[0]@B[1]+A[1]@B[0]])/2
    z = b.conj()*a
    dz = b.conj()*da+db.conj()*a
    def phased(v):
        return v[0]+PHASES[:, None]*v[1]
    q, dq = phased(z), phased(dz)
    neutral = norm(q, dq).sum(axis=-1)/2
    full = norm(q.sum(axis=1), dq.sum(axis=1))
    displaced = norm(q@offset, dq@offset)
    return charged[:, None], neutral, full, displaced


def output(parts, angles, shifted=False):
    a, b = [cos(2*x)**2 if x != pi/4 else 0. for x in angles]
    charged, neutral, full, displaced = parts
    parity = ((1-a)*(1-b)*(displaced if shifted else full)
              -(1-a)*b*charged-a*(1-b)*neutral)
    parity[0] += 1+a*b
    return parity/2


def ports(a, b, angles):
    blank = np.zeros_like(a)
    return output(contributions(a, b, blank, blank, np.ones(a.shape[1])), angles)[0]


def phasor(z):
    return complex(z[0]-z[2], z[1]-z[3])


def phase(bits):
    v, dv = map(phasor, bits)
    if abs(v) < 1e-12:
        raise ValueError("no coherent fringe")
    return (dv/v).imag


def control(pair, branch):
    states = []
    for s in pair:
        if branch == "multiplier":
            h = np.zeros_like(s["e"])
            h[0] = -s["e"][0]
        else:
            h = -s["h"][:, :5 if branch == "frozen" else 7].sum(axis=1)
        states.append(f.analytic(s["e"]-s["e"][0], h, None))
    return states


def read(pair, grid, probe, reference=None, detailed=True):
    gap = pair[1]["e"][0]-pair[0]["e"][0]
    # The unperturbed ground phase in each channel is common to both copies.
    # It commutes with the phase plate, port mixing and total parity.
    flat = np.array([s["u"][:, 0] for s in pair])/np.sqrt(2.)
    offset = np.cos(8*grid[len(grid)//2:])
    records = {name: {} for name in (*ANGLES, "displaced")}
    diagonal, dark = {}, {}
    error = 0.
    for t in f.TIMES:
        left = np.array([z[t] for z in probe])
        right = np.zeros_like(left) if reference is None else np.array([z[t] for z in reference])
        diff = left-right
        diagonal[t] = (diff[1, 0]-diff[0, 0]).imag
        def momentum(v):
            return np.array([s["u"]@q for s, q in zip(pair, v)])/np.sqrt(2.)
        da, db = momentum(left), momentum(right)
        parts = contributions(flat, flat, da, db, offset)
        for key, angles in ANGLES.items():
            records[key][str(t)] = output(parts, angles).tolist()
        records["displaced"][str(t)] = output(parts, BALANCED, True).tolist()
        # Independent check of the slope by directly rotating normalized rays.
        if detailed:
            h = 2e-5/max(1., np.linalg.norm(da), np.linalg.norm(db))
            def finite(scale):
                def state(d):
                    v = flat+scale*d
                    return v/np.linalg.norm(v)
                return ports(state(da), state(db), BALANCED)
            slope = (finite(h)-finite(-h))/(2*h)
            error = max(error, max(abs(slope-records["joint"][str(t)][1])))
        excited = np.linalg.norm(diff[:, 1:])**2/4
        clock = diagonal[t]**2/8
        delta = (da-db).ravel()
        total = np.linalg.norm(delta-flat.ravel()*np.vdot(flat, delta))**2/2
        dark[str(t)] = dict(excitation=excited, clock=clock, total=total)
    def rates(v):
        return [(v[t+dt]-v[t])/(dt*gap) for t, dt in f.WINDOWS]
    result = dict(diagonal=rates(diagonal), dark=dark, derivative_error=error)
    for name, entries in records.items():
        contrast = abs(phasor(entries["0"][0]))
        if contrast < 1e-12:
            result[name] = None
        else:
            result[name] = rates({int(t): -phase(v) for t, v in entries.items()})
    result["records"] = records if detailed else {"joint": records["joint"]}
    return result


def responses(pair, row, scale, rate=8):
    mat = f.c.material(row["kind"], row["variant"], row["held"])
    def side(index):
        mix = -7*f.c.GAIN*(mat["u"]*mat["c"][row["held"]])/(scale*f.recoil.RADII[index])
        drive = np.asarray(row["field"])[::8//rate, index]@mix.T
        return [f.convolve(drive, rate, s["e"]-s["e"][0], s["h"]) for s in pair]
    return side(0), side(1)


def flat_work(pair, kind, i, grid):
    ladder = f.internal.Ladder(3, grid, kind == "local")
    out = []
    for j, s in enumerate(pair):
        free = np.sqrt(ladder.free(i, j+3, 0.)[0][len(s["e"]):])
        wave = s["u"][:, 0]
        mass = s["e"][0]
        out.append(dict(mass=mass, threshold=ladder.m[i]+ladder.m[j+3],
                        energy=wave**2@free, variance=wave**2@free**2-(wave**2@free)**2))
    return out


def apparatus(kind, i, n):
    grid = "interference-"+str(n)
    if grid in f.internal.GRIDS:
        raise ValueError(grid)
    f.internal.GRIDS[grid] = (n, .32)
    try:
        pair = f.system(kind, i, grid)
        work = flat_work(pair, kind, i, grid)
        momenta = f.internal.grid(grid)[0]
    finally:
        del f.internal.GRIDS[grid]
    return pair, work, momenta


def errors(record):
    return [max(abs(np.subtract(record["joint"], record["diagonal"]))),
            max(abs(d["total"]-d["clock"]-d["excitation"]) for d in record["dark"].values()),
            record["derivative_error"]]


def shots(record, gap, scale):
    # Equal independent counts per phase at each endpoint. At flat input
    # p1=p3=3/4 and the real quadrature has contrast 1/2.
    phase = record["joint"][-1]*64*gap*scale
    asymptotic = 3/phase**2 if phase else None
    odd = record["dark"]["111"]["total"]*scale**2
    return dict(angle=phase, per_setting=asymptotic, odd=odd)
