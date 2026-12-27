"""Expose a three-body phase with the same two-body generator."""
from itertools import permutations
import numpy as np
from . import collision as c


def reflect(f):
    i = -np.arange(len(f))
    return f[i[:, None], i]


def launch(n, theta, t):
    if n % 4:
        raise ValueError("use complete quadrants")
    ids = np.arange(n)
    k = 2*np.pi*np.fft.fftfreq(n)
    allowed = ((4*ids//n) % 2 == 1) & (4*ids % n != 0)
    if np.any(allowed & allowed[-ids]):
        raise AssertionError("momentum supports intersect")

    def lobe(center):
        delta = (k-center+np.pi) % (2*np.pi)-np.pi
        return allowed*np.sin(2*k)**2*np.exp(-.25*(delta/.075)**2)

    lobes = [lobe(p) for p in (np.pi/2+theta/2, -np.pi/2+theta/2, -theta)]
    third = (-ids[:, None]-ids) % n
    f = sum(a[:, None]*b*d[third] for a, b, d in permutations(lobes))
    e = -2*np.cos(k)
    f = f*np.exp(1j*t*(e[:, None]+e+e[third]))
    return np.ascontiguousarray(np.fft.ifft2(f, norm="ortho")/np.sqrt(c.norm2(f)))


def numbers(z, modes):
    d = c.coords(len(z))
    remote = (abs(d) >= 16)
    direction = np.sign(d)*(abs(d) != len(z)//2)
    pairs = 3*abs(z.diagonal())**2
    r = dict(contact=pairs.sum(), triple=pairs[0]/3, remote=pairs[remote].sum(),
             signed=(pairs*remote)@direction)
    if modes is not None:
        w = c.channel(z, modes, 1, 16)
        for key in ("projected", "separated", "outward", "overlap"):
            r[key] = w[key]
    return r


def fringe(a, modes):
    b = reflect(a)
    mixture = numbers(a, modes)
    mixture["signed"] = 0.
    even, odd, plus, minus, held = (numbers((a+x*b)/np.sqrt(2), modes)
                                    for x in (1, -1, 1j, -1j, np.exp(1j*np.pi/3)))
    cosine = {k: (even[k]-odd[k])/2 for k in mixture}
    sine = {k: (plus[k]-minus[k])/2 for k in mixture}
    error = max(max(abs((even[k]+odd[k])/2-v), abs((plus[k]+minus[k])/2-v),
                    abs(cosine[k] if k == "signed" else sine[k]),
                    abs(v+.5*cosine[k]+np.sqrt(.75)*sine[k]-held[k]))
                for k, v in mixture.items())
    return dict(mixture=mixture, cos=cosine, sin=sine, held=held,
                error=error, odd_triple=odd["triple"])


def trial(n, theta, u, t, reverse=False):
    a = launch(n, theta, t)
    modes = c.orbitals(n, u) if u else None
    out, scale = c.propagate(a, u, 1, [t, 1.5*t, 2*t])
    states = [a, *out]
    rows = [fringe(z, modes) for z in states]
    base = [c.read(z, u, 1, None, 16) for z in states]
    e0 = base[0]["energy"]
    check = dict(norm=max(abs(x["norm"]-1) for x in base),
                 symmetry=max(x["exchange"] for x in base),
                 drift=max(abs(x["energy"]-e0) for x in base),
                 overlap=max(abs(np.vdot(reflect(z), z)) for z in states),
                 fringe=max(r["error"] for r in rows),
                 forbidden=max(r["odd_triple"] for r in rows),
                 initial=max(abs(rows[0]["cos"][k]) for k in
                             (("contact", "projected") if u else ("contact",))),
                 tail=scale["tail"])
    if not u:
        check["free"] = max(abs(r["cos"]["contact"]) for r in rows)
    if reverse:
        back = c.propagate(out[-1], u, 1, [-2*t])[0][0]
        check["reverse"] = np.sqrt(c.norm2(back-a))
    return dict(n=n, theta=theta, u=u, t=t, trace=rows, branch=base, checks=check,
                flags=[k for k, v in check.items() if v > 2e-10])
