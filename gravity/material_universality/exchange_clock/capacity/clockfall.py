"""Prescribed potentials. Compare beats and falling packets on the same unitary walk."""
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import walk as w

MASSES = (150, 50, 300)
DEPTHS = (6, 12, 18)
LAWS = ("phase", "inertia", "compensated")
SHARDS = (0, 1, 2)
BITS = w.BITS
GAP = 1/256
SIZES = (512, 1024)


def work(a, law):
    return {"phase": a, "inertia": np.tan(a), "compensated": 2*a-np.tan(a)}[law]


def trace(n, a, eps, law, bits, origin, reverse=False):
    j, ticks = np.arange(n)-n//2, n//4
    g = 2*eps/n
    target = np.arcsin(np.tan(a)*np.sinh(np.arctanh(.338)))
    k = (2*np.pi/n)*max(1, round(n*target/(2*np.pi)))
    speed = np.cos(a)*np.sin(k)/np.sqrt(1-(np.cos(a)*np.cos(k))**2)
    level = np.array([a-GAP/2, a+GAP/2])
    b = np.repeat([0., 0., 0., k, -k], 2)
    alpha = np.tile(level, 5)+np.tile(work(level, law), 5)*np.repeat([0.,eps,-eps,0.,0.], 2)
    omega = np.arccos(np.cos(alpha)*np.cos(b))
    spin = np.stack((np.ones_like(b),
                     (np.exp(1j*(b-omega))-np.cos(alpha))/np.sin(alpha)), axis=1)
    spin /= np.linalg.norm(spin, axis=1)[:, None]
    clock = np.exp(1j*b[:, None]*j)[:, :, None]*spin[:, None, :]/np.sqrt(n)
    packet = np.where(abs(j) < n/8, np.cos(j*4*np.pi/n)**2, 0.)
    packet = packet[:, None]*np.array([1., -1j])/(np.sqrt(2)*np.linalg.norm(packet))
    value = np.concatenate((clock, np.repeat(packet[None], 3, axis=0)))*np.exp(1j*origin)
    angles = np.concatenate((np.broadcast_to(alpha[:, None], (10, n)),
              a+work(a, law)*g*np.array([1., -1., 0.])[:, None]*j))
    initial = np.repeat(np.stack((value.real, value.imag), axis=3)[:, :, None],
                        len(w.RULES), axis=2)
    initial[:, :, 1:] = np.rint(initial[:, :, 1:]*2**bits)
    tally = np.zeros(len(w.RULES), dtype=np.int64)
    def decode(x):
        out = x[..., 0]+1j*x[..., 1]
        out[:, :, 1:] /= 2**bits
        return out
    def overlap(z):
        return (z[:10:2]*np.conj(z[1:10:2])).sum(axis=(1, 3))
    def advance(x):
        return w.shift(w.pulse(x, angles, 1, bits, tally), 1)
    x = advance(initial)
    z = decode(x)[10:]
    phase = (np.conj(z)*np.roll(z, -1, axis=1)).sum(axis=(1, 3))
    impulse = np.angle(phase)
    for _ in range(1, ticks):
        x = advance(x)
    z = decode(x)
    oi = overlap(decode(initial))
    of = overlap(z)
    beat = np.angle(of*np.conj(oi))/(ticks*GAP)
    theory = (omega[1::2]-omega[::2])/GAP
    analytic_error = float(np.max(abs(beat[:, 0]-theory)))
    if analytic_error > 1.e-10:
        raise ValueError("unrounded gap")
    density = (abs(z)**2).sum(axis=-1)
    total = density.sum(axis=1)
    den = total[10:]
    pos = (density[10:]*j[None, :, None]).sum(axis=1)/np.where(den>0, den, 1)
    invalid = ((abs(oi*of).min(axis=0)==0) | (abs(phase).min(axis=0)==0) |
               (den.min(axis=0)==0))
    if reverse:
        for _ in range(ticks):
            x = w.pulse(w.shift(x, -1), -angles, 1, bits)
        np.testing.assert_array_equal(x[:, :, 2:], initial[:, :, 2:])
    out = dict(rest=beat[0], lift=(beat[1]-beat[2])/(2*eps), up=beat[1], down=beat[2],
               motion=(beat[3]+beat[4])/2, asymmetry=beat[3]-beat[4],
               contrast=abs(of).min(axis=0), norm=abs(total-1).max(axis=0),
               first=-(impulse[0]-impulse[1])/(2*g*a),
               fall=-(pos[0]-pos[1])/(g*ticks*ticks), drift=pos[2],
               even_fall=((pos[0]+pos[1])/2-pos[2])/(g*ticks*ticks),
               wraps=tally, invalid=invalid)
    return dict(records={k:v.tolist() for k,v in out.items()}, analytic_error=analytic_error,
                origin=origin, wave=k, speed=speed, slow=np.sqrt(1-speed**2),
                gap=theory.tolist(), long_wave_fall=work(a,law)/np.tan(a))


def trial(mrad, depth, law, bits, shard):
    phases = [(i*len(SHARDS)+shard)*np.pi/(2*3*len(SHARDS)) for i in range(3)]
    return dict(key=[mrad,depth,law,bits,shard], grids={
        str(n):[trace(n,mrad/1000,2.**-depth,law,bits,origin) for origin in phases]
        for n in SIZES})


def reduce(packets):
    todo = set(product(MASSES, DEPTHS, LAWS, BITS, SHARDS))
    groups = {}
    for p, files in packets:
        a = files["clockfall.json"]
        key = tuple(p[k] for k in ("mrad","depth","law","bits","shard"))
        if key not in todo or key != tuple(a["key"]):
            raise ValueError("unexpected setting")
        todo.remove(key)
        for n in SIZES:
            group = groups.setdefault(key[:4]+(n,), [])
            group.extend(a["grids"][str(n)])
    if todo:
        raise ValueError("incomplete")
    rows = {}
    for key, group in sorted(groups.items()):
        group.sort(key=lambda r:r["origin"])
        if len(set(d["origin"] for d in group)) != 3*len(SHARDS):
            raise ValueError("phase grid")
        first = group[0]
        row = {k:v for k,v in first.items() if k not in ("records","origin","analytic_error")}
        row["analytic_error"] = max(d["analytic_error"] for d in group)
        for name in first["records"]:
            z = np.array([d["records"][name] for d in group], dtype=float)
            row[name] = dict(mean=z.mean(axis=0).tolist(), spread=np.ptp(z,axis=0).tolist(),
                       maximum=abs(z).max(axis=0).tolist(),
                       error=abs(z-z[:, :1]).max(axis=0).tolist())
        rows["/".join(map(str,key))] = row
    return dict(rows=rows, rules=w.RULES, gap=GAP)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-clockfall")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        from . import test_clockfall
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_clockfall)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("clock controls")
        m, d, law, b, j = sys.argv[1:]
        evidence("clockfall", trial(int(m), int(d), law, int(b), int(j)))
    verdict("diagnostic")
