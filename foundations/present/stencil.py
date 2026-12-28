"""Event-by-event reconstruction of the matter stencil on a finite causal cone."""
import numpy as np

from simulator.causal import Gate, audit, local, serial
from simulator.present.field import advance, profile


def site(h, u, past, left, here, right):
    rho = abs(here)**2
    return (2*(1-u*u)*here+u*u*(left+right))/(1+h*h*(1-2*rho+3*rho*rho)/2)-past


def gate(h, u, keys, initial):
    # Only the two prepared layers are constants. All later values arrive on ports.
    supplied = {p: initial[p] for p in keys if p in initial}
    pending = tuple(p for p in keys if p not in supplied)

    def update(*received):
        values = {**supplied, **dict(zip(pending, received))}
        return site(h, u, *(values[p] for p in keys))

    return Gate(pending, update)


def cone(n, v, u, a, kick, depth):
    h = 1/n
    x = np.arange(-depth, depth+1)*h
    prev, now = [profile(x, t, v, u, a) for t in (-h, 0.)]
    now[depth] += kick
    initial = {(t, j): complex(values[j+depth]) for t, values in ((-1, prev), (0, now))
               for j in range(-depth, depth+1)}
    gates, expected = {}, {}
    for t in range(1, depth+1):
        prev, now = now, advance(prev, now, h, u)
        # Discard both outer sites at each tick. No periodic data can enter.
        for j in range(t-depth, depth-t+1):
            inputs = ((t-2, j), (t-1, j-1), (t-1, j), (t-1, j+1))
            gates[t, j] = gate(h, u, inputs, initial)
            expected[t, j] = now[j+depth]
    schedules = [sorted(gates, key=lambda p: 5*p[0]+s*p[1]) for s in (-4, 0, 4)]
    results = [local(dict(reversed(list(gates.items())))),
               *(serial(gates, order) for order in schedules)]
    counts = None
    if depth <= 4:
        counts = audit(gates)
        results.append(counts.pop("wires"))
    error = max(abs(z[k]-expected[k]) for z in results for k in expected)
    return dict(events=len(expected), error=float(error), all=counts,
                schedules=[order[:3] for order in schedules])


def overwritten(n, u):
    """Two probes two pitches from one controllable impulse. Outer sites stay fixed."""
    h, length, mid = 1/n, 13, 6
    base = np.zeros(length)
    kick = base.copy()
    kick[mid] = .25

    def read(q):
        return [float(q[mid-2]), float(q[mid+2])]

    def sweep(q, order):
        q = q.copy()
        for j in order:
            q[j] = site(h, u, 0., q[j-1], q[j], q[j+1])
        return q

    row = dict(safe=read(advance(base, kick, h, u)-advance(base, base, h, u)))
    for name, order in [("forward", range(1, length-1)), ("backward", range(length-2, 0, -1))]:
        row[name] = read(sweep(kick, order)-sweep(base, order))
    return row
