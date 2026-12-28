"""Motion through an interference pattern, with two reduced mechanics controls."""
from math import cos, hypot, pi, sin, sqrt
from .push import Trial, ledger, mass, step
from .duration import start
from .radar import fit
from .shape import witnessed
from simulator.present.field import reference

K = pi/4


def flux(d, y):
    if abs(y) >= d/2:
        return 0.
    z = pi*y/d
    return ((4*pi/d*sin(z)*cos(z)**3)**2+K**2*cos(z)**8)/(35*K*K*d/128+5*pi*pi/(8*d))


def model(d, energy, coefficient, reflection, drag):
    def force(t, x, v):
        left = energy*.5*flux(d, x-t)
        right = energy*.5*flux(d, x+t)
        if drag:
            left *= (1-v)/(1+v)
            right *= (1+v)/(1-v)
        return (2*reflection*(left-right)
                +2*coefficient*sqrt(left*right)*cos(2*K*x))
    return force


def solution(d, coefficient, reflection, drag, n):
    """Fourth order integration in time relative to the passage of the envelope centre."""
    force = model(d, .2, coefficient, reflection, drag)
    m, h = mass(1, .4), 1/n

    def rhs(t, x, p):
        v = p/hypot(p, m)
        return v, force(t, x, v)

    x = p = 0.
    for j in range(-d*n//2, (d//2+92)*n):
        t = j*h
        a, b = rhs(t, x, p)
        e, f = rhs(t+h/2, x+a*h/2, p+b*h/2)
        g, k = rhs(t+h/2, x+e*h/2, p+f*h/2)
        l, r = rhs(t+h, x+g*h, p+k*h)
        x += h*(a+2*e+2*g+l)/6
        p += h*(b+2*f+2*k+r)/6
    return p


def sweep(d, n):
    c = Trial(n, length=d, g=3.)
    x, previous, now = start(c, "plus")
    initial = ledger(c, previous, now)
    data, history = [], []
    level = reference(0., c.u, c.a)["threshold"]
    for tick in range(1, (d+112)*n+1):
        previous, now = now, step(c, previous, now)
        if tick % (4*n) == 0:
            z = ledger(c, previous, now)
            rho = abs(now[0])**2
            history.append([tick/n, float((x*rho).sum()/rho.sum()), z["recoil"], z["beam"]])
        if tick >= (d+80)*n:
            data.extend(witnessed(previous[0], now[0], level, tick, n))
    z = ledger(c, previous, now)
    p = fit(data, d+80, d+112)
    return dict(kick=z["recoil"]-initial["recoil"], beam=z["beam"]-initial["beam"],
                velocity=p["v"] if p else None, energy=z["E"]-initial["E"],
                balance=z["P"]-initial["P"], history=history)
