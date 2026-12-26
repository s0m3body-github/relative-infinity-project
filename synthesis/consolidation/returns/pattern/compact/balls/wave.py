"""Independent unit-Courant split. No spectral parameters enter the packets or evolution."""
from math import cos, sin, pi
import numpy as np
from numba import njit


def packets(x, index):
    def bump(x):
        d = 1-(x/4)**2
        y = np.zeros_like(d)
        y[d > 0] = np.exp(-1/d[d > 0])
        return y
    core = bump(x)
    f = core+np.exp(1j*pi*index/16)*(bump(x-12)+bump(x+12))/2
    return f*np.sqrt(.8/((x[1]-x[0])*(core@core)))


def soliton(t, x):
    a, b = pi/6, 3/8
    gamma = 1/np.sqrt(1-b*b)
    y = gamma*(x-b*t)*sin(a)
    k = np.tan(a/2)
    f = np.arctan(k*np.tanh(y))
    amp = np.sqrt(2*k*sin(a)/(1+(k*np.tanh(y))**2))/np.cosh(y)
    phase = cos(a)*gamma*(b*x-t)
    return tuple(np.sqrt(gamma*(1+s*b))*amp*np.exp(1j*(phase+s*f)) for s in (1, -1))


@njit
def steps(u, v, n, start, stop, packet):
    # Half local rotation, half nonlinear kick, stream, then undo the ordering.
    # Combine adjacent mass half-steps inside this call.
    p, q = np.zeros_like(u), np.zeros_like(v)
    half = .5/n
    h, k, f, g = cos(half), -1j*sin(half), cos(2*half), -1j*sin(2*half)
    for it in range(start, stop):
        radius = (16*n+it) if packet else len(u)//2-1
        left, right = len(u)//2-radius, len(u)//2+radius
        for i in range(left, right+1):
            a, b = u[i], v[i]
            if it == start:
                a, b = h*a+k*b, h*b+k*a
            x, y = half*(b.real*b.real+b.imag*b.imag), half*(a.real*a.real+a.imag*a.imag)
            p[i+1] = a*complex(cos(x), sin(x))
            q[i-1] = b*complex(cos(y), sin(y))
        for i in range(left-1, right+2):
            a, b = p[i], q[i]
            x, y = half*(b.real*b.real+b.imag*b.imag), half*(a.real*a.real+a.imag*a.imag)
            a, b = a*complex(cos(x), sin(x)), b*complex(cos(y), sin(y))
            if it+1 == stop:
                u[i], v[i] = h*a+k*b, h*b+k*a
            else:
                u[i], v[i] = f*a+g*b, f*b+g*a


def area(rho, i, r, n):
    return float((rho[i-r+1:i+r].sum()+.5*(rho[i-r]+rho[i+r]))/n)


def resolved(a, b):
    return max(abs(x-y) for x, y in zip(a, b, strict=True)) > .02


def trial(index, n):
    packet = index != 0
    m = (620 if packet else 140)*n
    x = np.arange(-m, m+1)/n
    if packet:
        u = packets(x, index)
        v = u.copy()
        prior = float(abs(abs(u)**2-abs(packets(x, 13))**2).max()*2)
    else:
        u, v = soliton(0, x)
        prior = 0.
    init = float((abs(u)**2+abs(v)**2).sum()/n)
    history, drift, start = [], 0., 0
    for end in (range(400, 601, 10) if packet else [40]):
        steps(u, v, n, start, end*n, packet)
        start = end*n
        rho = abs(u)**2+abs(v)**2
        drift = max(drift, abs(float(rho.sum()/n)-init))
        if packet:
            lo, hi = m+(end*n+24)//25, m+11*end*n//100
            i = int(lo+np.argmax(rho[lo:hi+1]))
            a, b, c = rho[i-1:i+2]
            if not (lo < i < hi and 2*b > a+c):
                raise ValueError("unresolved cone peak")
            centre = (i-m+.5*(c-a)/(2*b-a-c))/n
            history.append([end, float(centre), area(rho, i, 12*n, n), area(rho, i, 18*n, n)])
    result = dict(flags=[], index=index, n=n, initial=init, drift=drift, prior=prior)
    if packet:
        fit = np.polyfit(*np.array(history).T[:2], 1)
        result.update(history=history, speed=float(fit[0]), intercept=float(fit[1]),
                      sites=[area(rho, m+i*n, 12*n, n)/2.4 for i in range(24, 67, 12)])
    else:
        a, b = soliton(40, x)
        result.update(relative=float(np.sqrt((abs(a-u)**2+abs(b-v)**2).sum()/(init*n))))
    if drift >= 1e-8 or prior >= 1e-12:
        result["flags"].append("drift or initial intensity")
    return result
