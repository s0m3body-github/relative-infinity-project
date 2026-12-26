"""Check the sine sources, their measured phase cost and two Hamiltonian controls."""
from math import cos, sin, sqrt, pi, fsum, log
import numpy as np


def sine(n,L):
    if n%3 or L < 1 or 6*L > n:
        raise ValueError("Need an integer centre and support away from both ends")
    centre = n//3
    x = np.arange(centre-L,centre+L+1)
    w = np.sin(np.arange(1,2*L+2)*pi/(2*L+2))/sqrt(L+1)
    mean = float(x@(w*w))
    variance = float(((x-centre)**2)@(w*w))
    overlap = float(w[1:]@w[:-1])
    visibility = float((w[1:]*w[:-1])@np.sqrt((x[:-1]+1)*(n-x[:-1]))/n)
    loss = 4/9 - 2*sqrt(2)*visibility/3
    # Finite Fourier measurement has n+2 outputs. Check exact and off-grid phases.
    def cost(theta):
        amplitude = np.zeros(n+2,complex)
        amplitude[x] = w*np.exp(1j*x*theta)
        prob = np.abs(np.fft.fft(amplitude))**2/(n+2)
        return float(prob@(2-2*np.cos(2*pi*np.arange(n+2)/(n+2)-theta)))
    errors = [cost(theta) for theta in (0.,13*pi/16,14*pi/16,15*pi/16,2.857)]
    expected = 2-2*cos(pi/(2*L+2))
    flags = []
    if abs(mean-centre)>1e-10 or abs(overlap-1+expected/2)>1e-12:
        flags.append("profile")
    if min(errors)<0 or max(abs(x-expected) for x in errors)>1e-12:
        flags.append("Fourier")
    if not (0<loss<=pi*pi/(8*(L+1)**2)+3*(L/n)**2 and
            variance<=n/2+n*n*loss):
        flags.append("depletion")
    # Superpose the two occupation endpoints with weights 2/3 and 1/3.
    # An offset 2pi/n returns the exact same state even at order-n deviation.
    return dict(n=n,width=L,mean=mean,variance=variance,coherence=visibility,
                depletion=loss,product_variance=2*n/9,alias_spacing=2*pi/n,
                endpoints_variance=2*n*n/9,chord_cost=expected,observed=errors,flags=flags)


def circulation(redistribute):
    # Counterclockwise line integral of s (dJ1 + 2 dJ2) around [1,2] x [1,2].
    def primitive(x,y):
        return log(1+x+(0 if redistribute else 2*y))
    across = [primitive(2,y)-primitive(1,y) for y in (1,2)]
    up = [2/(1+x) if redistribute else primitive(x,2)-primitive(x,1) for x in (1,2)]
    return fsum((across[0],up[1],-across[1],-up[0]))


def rates(x,y,g):
    return 1+g*y,2+g*x


def actions():
    rows = []
    for g in (0.,.01,.1,.25):
        # Match the complete perturbed energy, not just H0.
        for x in (1.,2.):
            y = (5-x)/(2+g*x)
            a,b = rates(x,y,g)
            rows.append(dict(coupling=g,J=[x,y],energy=x+2*y+g*x*y,ratio=a/b,
                             common_ratio=(1/(1+x))/(2/(1+x))))
    return dict(loop=[circulation(z) for z in (False,True)],pairs=rows,
                flags=["energy"] if any(abs(row["energy"]-5)>1e-13 for row in rows) else [])
