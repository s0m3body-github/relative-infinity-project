"""Descriptive control using the same two EEG leads."""
from functools import lru_cache
from statistics import mean
import numpy as np


@lru_cache(maxsize=1)
def projection():
    # Direct projection at the 61 specified frequencies for a 20 s window.
    u = np.arange(10000)/10000
    return np.exp(2j*np.pi*np.outer(np.arange(20,81),u))


def power(signal):
    if signal.shape!=(10000,):
        raise ValueError("use a 20 second, 500 Hz trace")
    taper = np.hanning(10001)[:-1]
    y = (signal-signal.mean())*taper
    ft = np.fft.rfft(y)
    a = 2*np.sum(abs(ft[20:81])**2)/(500*np.sum(taper**2)*20)
    # Independent positive-exponent DFT and the periodic Hann mean square.
    coeff = np.einsum("ij,j->i",projection(),y)
    b = 16/3*np.sum(abs(coeff/10000)**2)
    return float(a),float(b)


def residual(x,y):
    if not x:
        return []
    u,v = mean(x),mean(y)
    den = sum((z-u)**2 for z in x)
    slope = sum((s-u)*(t-v) for s,t in zip(x,y,strict=True))/den if den else 0
    return [(t-v)-slope*(s-u) for s,t in zip(x,y)]
