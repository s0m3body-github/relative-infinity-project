"""Static hopping clock. Use the exact unitary change of frame on the path."""
from math import comb, pi
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom

LAST = 720
SPAN = 1200
OMEGA = pi/(2*SPAN)
L = np.arange(LAST+1)
J = OMEGA*np.sqrt((L[:-1]+1)*(LAST-L[:-1]))


def bound():
    return float(2*max(J))


def weights(t):
    if t==SPAN:
        return (L==LAST).astype(float)
    if t==SPAN/2:
        return np.array([comb(LAST,int(x))/2**LAST for x in L])
    return binom.pmf(L,LAST,np.sin(OMEGA*t)**2)


def outside(t,arrival):
    return float(weights(t)[(L<arrival)|(L>LAST-arrival)].sum())


def timing(chip,t,record):
    # The second local gate lies between the last held position and the return.
    q = weights(t)
    return float(q[chip.arrival:(LAST+1-chip.arrival if record=="undo" else None)].sum())


def benchmark(t):
    h = diags([J,J],[-1,1],shape=(LAST+1,LAST+1),format="csr")
    x = np.zeros(LAST+1,complex)
    x[0] = 1.
    z = expm_multiply(-1j*t*h,x,traceA=0.)
    a = (-1j)**(L%4)*np.sqrt(weights(t))
    return dict(t=t,amplitude=float(max(abs(z-a))),norm=float(abs(np.vdot(z,z)-1)),
                energy=float(abs(np.vdot(z,h@z))),second=float(abs(np.linalg.norm(h@z)**2-J[0]**2)),
                link=float(max(J)),speed=bound())


def path_record(chip,positions,t):
    """Average pointer position over the clock, including both halves of the trip."""
    path = np.minimum(L,LAST-L)
    x = np.where(path<=24,path-12,36-path)
    x = np.where(path<=36,x,0)
    q = weights(t)
    cells = np.zeros(133)
    start = chip.arrival-67
    before = path<=start
    np.add.at(cells,66+x[before],q[before])
    steps = np.minimum(66,path[~before]-start)
    for station,p in zip(chip.stations,positions,strict=True):
        trace = np.sign(station)*np.minimum(steps,abs(station))
        np.add.at(cells,66+trace,p*q[~before])
    return cells
