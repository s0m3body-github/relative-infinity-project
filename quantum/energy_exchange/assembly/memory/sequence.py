"""An externally supplied stream of packets. Only M's spin passes between them."""
from functools import lru_cache
import json
from math import log2
from pathlib import Path
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply
from .. import collision as c
from . import write as w

D = Path(__file__).parent
TIMES = (0, 1, 16, 128, 256, 512, 1024, 2048, 4096, 16384)


@lru_cache(None)
def archive(name):
    return json.loads((D/name).read_text())["results"]


def source(key):
    x = archive("writes.json")[key]
    i = key.rsplit("-", 1)[0]+"-plain"
    plain = archive("../nodes.json")[i]["series"]
    return x["trace"][-1], {k: v[-1] for k, v in plain.items()}


def entropy(x):
    return 0. if x <= 0 or x >= 1 else -x*log2(x)-(1-x)*log2(1-x)


def matrix(h, p, visibility, noise, switch):
    # Rows and columns refer to spin value in a frame following the current source.
    # A source switch reverses that frame after the collision, without acting on M.
    transition = np.eye(2)
    for m in (0, 1):
        a = p*(1+(1 if m == h else -1)*visibility)/4
        transition[m, m] -= a
        transition[1-m, m] += a
    for error in (noise, switch):
        transition = (1-error)*transition+error*transition[::-1]
    return transition


def track(p, count, visibility, noise, switch, start=.5):
    m = matrix(0, p, visibility, noise, switch)
    state = np.linalg.matrix_power(m, count)@np.array([1-start, start])
    return float(state[1]/state.sum())


def exhaust(p, v, noise, switch, steps):
    # Enumerate visitor bits, phase mixture, writes, storage faults and source changes.
    def tree(h, m, n):
        if not n:
            return float(m != h)
        total = 0.
        for b in (0, 1):
            good = (1+(1 if h == b else -1)*v)/2
            for active, share in ((True, good), (False, 1-good)):
                if not share:
                    continue
                chance = p if active and m == b else 0.
                for write, weight in ((0, 1-chance), (1, chance)):
                    if not weight:
                        continue
                    for e in (0, 1):
                        for f in (0, 1):
                            wt = (noise if e else 1-noise)*(switch if f else 1-switch)
                            total += .5*share*weight*wt*tree(h ^ f, m ^ write ^ e, n-1)
        return total
    explicit = sum(tree(h, m, steps) for h in (0, 1) for m in (0, 1))/4
    return abs(explicit-track(p, steps, v, noise, switch))


def challenge(key, accuracy, v=1.):
    # Accuracy is Pr(M != H) before a new visitor pair. H is never read by M.
    on, off = source(key)
    p = on["even"]["mark"]
    row = dict(accuracy=accuracy, information=1-entropy(accuracy))
    for k in ("contact", "separated"):
        out = 0.
        for m, prob in ((0, 1-accuracy), (1, accuracy)):
            for b in (0, 1):
                mix = (1+(1 if b == 0 else -1)*v)/2
                law = on if m == b else off
                out += prob*.5*(mix*law["even"][k]+(1-mix)*law["odd"][k])
        row["pair" if k == "separated" else k] = out
    a, d = (1+v)*p/2, (1-v)*p/2
    row["next"] = .5*((1-accuracy)*a+accuracy*d)
    row["flip_entropy"] = .5*((1-accuracy)*entropy(a)+accuracy*entropy(d))
    return row


def controls(key):
    p = source(key)[0]["even"]["mark"]
    a = track(p, 1024, 1., 0., 0.)
    # Construct a second preparation by mixing fixed spin conditions on a fixed challenge.
    known = [challenge(key, float(m)) for m in (0, 1)]
    matched = {k: (1-a)*known[0][k]+a*known[1][k] for k in known[0]}
    matched["information"] = 1-entropy(a)
    out = {"learned": challenge(key, a), "flipped": challenge(key, 1-a), "plain": challenge(key, .5),
           "matched": matched, "shuffled": challenge(key, track(p, 1024, 1., 0., .5)),
           "zero_at_H0": known[0], "zero_at_H1": known[1]}
    out["alternating"] = 1-.5*(1-p)**512
    out["only_zero"] = 1-.25*(1+(1-p)**1024)
    out["common_zero"] = .5
    out["disconnected"] = challenge(key, .5)
    out["adapt_after_switch"] = {str(n): track(p, n, 1., 0., 0., 1-a) for n in TIMES}
    out["replay"] = {str(n): challenge(key, track(p, n, 1., 0., 0.)) for n in TIMES}
    return out


def stopped(key, count):
    # An excited M is routed into a separate inactive port, with its record retained.
    q = archive("binary.json")[key]["trace"]
    t = np.eye(3)
    for m, name in enumerate(("even", "odd")):
        r = q[name][-1]
        t[m, m] -= (r["mark"]+r["intermediate"])/2
        t[1-m, m] += r["mark"]/2
        t[2, m] += r["intermediate"]/2
    state = np.linalg.matrix_power(t, count)@np.array([.5, .5, 0.])
    return (state/state.sum()).tolist()


def screen(key, v, noise, switch):
    p = source(key)[0]["even"]["mark"]
    hist = {}
    for n in TIMES:
        a = track(p, n, v, noise, switch)
        decay = (1-p/2)*(1-2*noise)*(1-2*switch)
        bias = (1-2*noise)*(1-2*switch)*p*v/4
        target = .5+bias*(1-decay**n)/(1-decay) if decay != 1 else .5
        row = challenge(key, a, v)
        row["error"] = abs(a-target)
        hist[str(n)] = row
    return dict(p=p, visibility=v, storage=noise, switches=switch, history=hist,
                flags=["recurrence"] if max(x["error"] for x in hist.values()) > 1e-10 else [])


def pulse(n):
    # Coordinate representation of two degenerate visitor spin values, retaining all outputs.
    d = n*n
    h = lil_matrix((8*d, 8*d))
    for s in range(8):
        for i in range(n):
            for j in range(n):
                y = s*d+i*n+j
                h[y, y] = -2*((i == j)+(i == 0)+(j == 0))
                if i == 0 and j == 0 and s in (0, 7):
                    h[y, (7-s)*d] = -2
                for a, b in ((1, 0), (0, 1), (1, 1)):
                    for t in (1, -1):
                        h[y, s*d+(i+t*a) % n*n+(j+t*b) % n] = -1
    return h.tocsr()


def joint(h, m, first, second):
    # Both orbital registers and all four visitors are kept. M is the only shared bit.
    n = 12
    d = 4*n*n
    op = -1.7j*pulse(n)
    x = np.arange(n)
    branch = np.exp(2j*np.pi*4*(x[:, None]+x)/n)/n
    even = (branch+branch.conj())/np.sqrt(2)
    odd = (branch-branch.conj())/np.sqrt(2)
    p = c.norm2(w.evolve(even, 2., [1.7])[0][1][0])

    def visitors(bit):
        v = np.zeros((4, n, n), complex)
        v[3*bit] = even if h == bit else odd
        return v.ravel()

    start = np.zeros((2, d, d), complex)
    start[m] = np.outer(visitors(first), visitors(second))

    def apply(state, active, inverse=False):
        a = state.swapaxes(active, 1)
        y = expm_multiply(-op if inverse else op, a.reshape(2*d, d))
        return y.reshape(2, d, d).swapaxes(active, 1)

    after = apply(start, 1)
    final = apply(after, 2)
    ret = apply(apply(final, 2, True), 1, True)
    tagged = final.copy()
    tagged[1] *= -1
    phase_return = apply(apply(tagged, 2, True), 1, True)
    observed_echo = abs(np.vdot(start, phase_return))**2
    # A retained orthogonal copy of the carrier dephases the two return paths.
    # The unlabelled return is the equal mixture of the identity and Z experiments.
    copied_echo = .5*(abs(np.vdot(start, ret))**2+observed_echo)
    spin = final.reshape(2, -1)
    reduced = spin@spin.conj().T
    dist = np.eye(2)[m].copy()
    for bit in (first, second):
        a = dist[bit]*p if h == bit else 0.
        dist[bit] -= a
        dist[1-bit] += a
    errors = dict(returned=float(np.linalg.norm(ret-start)), tagged=abs(observed_echo-(dist[0]-dist[1])**2),
                  copied=abs(copied_echo-dist@dist),
                  reduced=float(np.linalg.norm(reduced-np.diag(dist))))
    return dict(source=h, carrier=m, visitors=[first, second], p=p, observed=reduced[1, 1].real,
                forecast=dist[1], phase_echo=observed_echo, copied_echo=copied_echo,
                checks=errors, flags=[k for k, v in errors.items() if v > 1e-10])
