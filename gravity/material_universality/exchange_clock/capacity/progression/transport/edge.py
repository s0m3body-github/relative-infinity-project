"""An independent path count for the two outer occupied return sites."""
from itertools import product
import unittest
import numpy as np
from scipy.special import ndtr
from rip_queue.science import evidence, verdict
from . import protocol

# Remove global signs. Forward map in thesis Eq. 6.9, inverse in Eq. 6.22.
F = ((1,1),(-1,1))
R = ((1,-1),(1,1))


def paths():
    # The first splitter sends (1,i) to equal magnitudes with relative phase i.
    # The two turnaround shifts share a spin. The final rotation cancels under spin sum.
    out = []
    for choices in product((0,1),repeat=11):
        spins = choices[:6]+choices[5:]
        steps = [(-1)**(a+i) for i,a in enumerate(spins)]
        if steps[5]+steps[6]:
            raise AssertionError("turn displacement")
        amp = 1j**choices[0]
        for j in range(1,len(choices)):
            coin = F if j<6 else R
            amp *= coin[choices[j]][choices[j-1]]
        out.append((sum(steps)//2,spins[-1],sum(spins),amp))
    return out


def interfere(phi):
    V = np.zeros((len(phi),13,2),complex)
    for site,spin,k,sign in paths():
        V[:,site+6,spin] += sign*np.exp(1j*phi*k)
    return (abs(V)**2).sum(axis=2)/2048


def table(phi):
    c,d = np.cos(2*phi),np.cos(4*phi)
    return np.array([np.ones_like(c),6+4*c,11-2*d-4*c,12-4*d,
                     19+6*d-12*c,14+12*c,np.ones_like(c)]).T/64


def detector(n,sigma,drift):
    # Independent Gaussian localisation in two images, in units of one site.
    if sigma==0 and drift==0:
        return np.eye(n)
    # Reflect both tails into the negative half before subtracting CDF values.
    offset = abs(np.arange(n)[None,:]-np.arange(n)[:,None]-drift)
    scale = np.sqrt(2)*sigma
    return ndtr((.5-offset)/scale)-ndtr((-.5-offset)/scale)


def bound():
    rows = paths()
    c = [sum(a==k for a,_,_,_ in rows) for k in range(-6,7)]
    minimum = protocol.OBS[-2]-2*protocol.ERR[-2]
    single = c[-2]**2/len(rows)
    total = 4/1024
    both = minimum+protocol.OBS[1]-2*protocol.ERR[1]
    published = protocol.curves()["inhomogeneous"]["p"]
    return dict(counts=c,single=single,minimum=float(minimum),two_unbalanced_initial=total,
                two_minimum=float(both),data=float(protocol.OBS[-2]),error=float(protocol.ERR[-2]),
                pull=float((single-protocol.OBS[-2])/protocol.ERR[-2]),
                printed=published[-2],printed_minus_bound=published[-2]-single,
                conditional_acceptance_ceiling=float(single/minimum))


if __name__=="__main__":
    from . import test_edge
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_edge)).wasSuccessful():
        raise AssertionError("path controls")
    evidence("edge",bound())
    verdict("diagnostic")
