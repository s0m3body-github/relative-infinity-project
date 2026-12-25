"""The observer reads only noisy contrast and current. No access to either draw."""
from functools import lru_cache
import math
import numpy as np
from . import vector

T = 1/512
BUDGET = 5e-9/T+2e-5
REL = .0005


def arms(p, h):
    return [(p, h), (.5+h, .5-p)]


def identify(row):
    if set(row) != {"J", "Z"} or not row["J"] > 0:
        raise ValueError("Unexpected measurement channels")
    J = row["J"]
    first, last = np.array(row["Z"])
    x, y = (4*first-last)/T
    if not np.isfinite([x, y, J]).all():
        raise ValueError("Invalid measurement")
    uncertain = min(abs(x), abs(y)) <= BUDGET
    rec = dict(abstain=bool(uncertain), slope=[x, y])
    if uncertain:
        return rec
    # Positive coupling and current are part of the specified design.
    if y < 0:
        raise ValueError("Phase outside positive coupling family")
    p, h = y*y/(x*x+y*y), -x*y/(x*x+y*y)
    yl, yh = y-BUDGET, y+BUDGET
    pl = yl**2/(yl**2+(abs(x)+BUDGET)**2)
    ph = yh**2/(yh**2+(abs(x)-BUDGET)**2)
    jl, jh = J/(1+REL), J/(1-REL)
    rec.update(p=p, h=h, lam=y/(2*J*p**2), p_bounds=[pl, ph],
               lam_bounds=[yl/(2*jh*ph**2), yh/(2*jl*pl**2)])
    return rec


def predict(p, h, lam, n):
    x = np.arange(-32*n, 32*n)/n
    k = 2*np.pi*np.fft.fftfreq(len(x), 1/n)
    w = np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
    c = np.array([1-p-1j*h, p+1j*h])
    z = np.stack([w, w.conj()])[:, None, :]*c[None, :, None]
    m = 1-.07*np.tanh(x/1.5)
    dt = .5/n

    def rhs(state):
        return vector.rhs(state, k, m, lam)

    for _ in range(2*n):
        a = rhs(z)
        b = rhs(z+.5*dt*a)
        c = rhs(z+.5*dt*b)
        d = rhs(z+dt*c)
        z += dt/6*(a+2*(b+c)+d)
    rho = (abs(z)**2).sum(axis=(0, 1))
    i = 32*n
    rate = -(rhs(z)[:, :, i].sum()/z[:, :, i].sum()).imag/math.cos(.85)
    return np.array([np.sum(x*rho)/rho.sum(), rate])


@lru_cache(None)
def reference(n):
    return predict(0., 0., 0., n)


def forecast(row):
    result = identify(row)
    if not result["abstain"]:
        cases = arms(result["p"], result["h"])
        for key, n, lam in (("coarse", 32, result["lam"]), ("forecast", 64, result["lam"]),
                            ("fixed", 64, 1/3)):
            result[key] = [(predict(p, h, lam, n)-reference(n)).tolist() for p, h in cases]
    return result
