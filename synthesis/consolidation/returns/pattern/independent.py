"""Free one binary phase at a time without moving or dimming any packet."""
from pathlib import Path
import math
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import outgoing as o, information

SITES = (12, -12, 24, -24, 36, -36, 48, -48)
TIMES = (0, 2, 4, 8, 16, 32, 64, 100)
CENTRES = (0, -24, 24)
BLOCKS = ["thirring"+str(j) for j in range(16)]
GRID = dict(block=["linear"]+BLOCKS, mesh=["low", "middle", "high"])
RESOLUTION = dict(low=16, middle=32, high=64)
SCALE = 1_000_000


def archive():
    return dict(code=sha(Path(__file__)), field=o.archive(),
                cover=sha(Path(information.__file__)))


def core(x, n):
    f = np.zeros_like(x)
    mask = abs(x) < 4
    f[mask] = np.exp(-1/(1-(x[mask]/4)**2))
    return f*np.sqrt(.8*n/np.dot(f, f))


def signs(mask):
    return [1.]+[-.25 if mask & (1 << j) else .25 for j in range(len(SITES))]


def prepare(x, n, mask):
    f = core(x, n)
    u = sum(a*np.roll(f, n*pos) for a, pos in zip(signs(mask), (0,)+SITES, strict=True))
    return np.array([u, u], complex)


def record(z, n):
    y = np.sum(abs(z)**2, axis=0)
    out = []
    for c in CENTRES:
        i = len(y)//2 + c*n
        w = y[i-12*n:i+12*n+1]
        out.append((w.sum()-.5*(w[0]+w[-1]))/n*100/2.4)
    return np.array(out)


def linear(n, times=TIMES):
    # Translation invariance. Advance one compact packet, then combine the
    # shifted complex amplitudes in each aperture before taking intensities.
    x = o.g.m.grid(n, 160)
    f = core(x, n)
    z = np.array([f, f], complex)
    a = np.array([signs(j) for j in range(256)])
    result = np.empty((256, len(times), 3))
    now = 0
    for j, t in enumerate(times):
        if t > now:
            o.advance(z, n, "linear", (t-now)*n, (now+4)*n+1)
        now = t
        for k, c in enumerate(CENTRES):
            b = []
            for pos in (0,)+SITES:
                i = len(x)//2 + n*(c-pos)
                w = z[:, i-12*n:i+12*n+1].copy()
                w[:, [0, -1]] /= np.sqrt(2)
                b.append(w.ravel())
            b = np.array(b)
            gram = (b.conj() @ b.T).real
            result[:, j, k] = (a*(a @ gram)).sum(axis=1)/n*100/2.4
        if abs(np.sum(abs(z)**2)/n-1.6) > 1e-8:
            raise ArithmeticError("linear charge drift")
    return result


def run(block, mesh):
    n = RESOLUTION[mesh]
    if block == "linear":
        out = linear(n).tolist()
        audits = []
    else:
        x = o.g.m.grid(n, 160)
        start = 16*BLOCKS.index(block)
        out, audits = [], []
        for mask in range(start, start+16):
            z = prepare(x, n, mask)
            def totals():
                f = o.fields(z, n, "0")
                return [float(f[key].sum()/n) for key in ("Q", "P", "E")]
            initial = totals()
            history = [record(z, n).tolist()]
            for a, b in zip(TIMES, TIMES[1:]):
                o.advance(z, n, "0", (b-a)*n, (a+52)*n+1)
                history.append(record(z, n).tolist())
            out.append(history)
            audits.append([initial, totals()])
    return dict(parameters=dict(block=block, mesh=mesh), inputs=archive(),
                values=out, audits=audits)


def certificate(values, epsilon, delta=0.):
    # Use integer micro-points, with one extra micro-point reserved for rounding.
    y = np.rint(values*SCALE).astype(np.int64)
    budget = math.ceil(delta*SCALE)+1
    r = information.cover(y, int(epsilon*SCALE), budget)
    return dict(r, allowance=budget)


def assess(grids):
    fine = grids[-1]
    if fine.shape != (256, len(TIMES), 3):
        raise ValueError("missing phase history")
    report = {}
    for d in range(1, 9):
        # Higher bits stay at phase zero. Every level contains the previous one.
        views = grids[:, :1<<d]
        checks = {}
        for name, a in (("central100", views[:, :, -1, :1]),
                        ("central_history", views[:, :, :, 0]),
                        ("three_through32", views[:, :, :6].reshape(3, 1<<d, -1)),
                        ("three_history", views.reshape(3, 1<<d, -1))):
            step = float(np.max(abs(a[-1]-a[-2])))
            checks[name] = dict(one=certificate(a[-1], 1.), step=step,
                sensitivity=certificate(a[-1], 1., step),
                other_mesh_bits=[certificate(z, 1.)["bits"] for z in a[:2]],
                precision_bits={str(e):certificate(a[-1], e)["bits"] for e in (.5, 2.)})
        report[str(d)] = checks
    mirror = [((j & 85)<<1) | ((j & 170)>>1) for j in range(256)]
    reflection = float(np.max(abs(grids-grids[:, mirror][:, :, :, [0, 2, 1]])))
    early = float(np.ptp(grids[:, :, :2], axis=1).max())
    return dict(levels=report, mirror_error=reflection, early_spread=early,
                micro_pp=np.rint(fine*SCALE).astype(np.int64).tolist())


def evaluate():
    source = archive()
    rows, hashes = collect("recurring-independent-run", GRID, lambda r:r["inputs"] == source)
    groups, flags, diagnostics = {}, [], {}
    for mesh in GRID["mesh"]:
        data = np.array([a for b in BLOCKS for a in rows[b, mesh]["audits"]])
        spread = float(np.ptp(data[:, 0], axis=0).max())
        drift = abs(data[:, 1]-data[:, 0]).max(axis=0)
        diagnostics[mesh] = dict(initial=data[0, 0].tolist(), spread=spread, drift=drift.tolist())
        if spread>1e-9 or max(drift[:2])>1e-6 or drift[2]>.001:
            flags.append([mesh, "initial equality or conservation"])
    for law, blocks in (("linear", ["linear"]), ("thirring", BLOCKS)):
        grids = np.array([[y for b in blocks for y in rows[b, m]["values"]] for m in GRID["mesh"]])
        r = assess(grids)
        if max(r["mirror_error"], r["early_spread"])>1e-7:
            flags.append([law, "symmetry or causality"])
        groups[law] = r
    return dict(inputs=hashes, archive=source, diagnostics=diagnostics, flags=flags,
                sites=SITES, times=TIMES, centres=CENTRES, scale=SCALE, groups=groups)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        evidence("summary", evaluate())
    else:
        evidence("reading", run(*sys.argv[1:]))
    verdict("diagnostic")
