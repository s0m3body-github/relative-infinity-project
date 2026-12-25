"""Recovery laws with a common equal-time distribution and different histories."""
import math
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from rip_queue.data import sha
from .local import AREA

L = math.log(4)
WINDOWS = (.5,1.,2.)
ETAS = (-1,0,1)
FIELDS = ("A","B","A_re","A_im","B_re","B_im","joint_re","joint_im",
          "swap_re","swap_im","common_re","common_im")
F = np.array([1,-1,0,0])
G = np.array([0,0,1,-1])


def outputs(x,y,turns,weight):
    a = L-np.maximum(x,y)
    b = L-x
    w = np.pi*turns/L
    def integral(z):
        return np.sum(weight*z)
    def pair(z):
        v = integral(np.exp(1j*w*z))
        return [v.real,v.imag]
    return np.array([integral(a),integral(b),*pair(-a),*pair(-b),
                     *pair(b-a),*pair(a-b),*pair(a-a)])


def integrate(eta,turns,order):
    z,w = np.polynomial.legendre.leggauss(order)
    r = (z[:,None]+1)/2
    t = (z[None,:]+1)/2
    prob = w[:,None]*w[None,:]/64
    result = np.zeros(len(FIELDS))
    def time(u):
        return np.minimum(-np.log1p(-u),L)
    for i in range(4):
        for j in range(4):
            if i==j:
                # The max is smooth within each half-square, including the censored one.
                a,b = time((i+r)/4),time((j+r*t)/4)
                result += outputs(a,b,turns,prob*r)+outputs(b,a,turns,prob*r)
            else:
                density = 1+eta*(F[i]*G[j]+G[i]*F[j])
                result += outputs(time((i+r)/4),time((j+t)/4),turns,prob*density)
    return result


def independent(turns):
    iw = 1j*np.pi*turns/L
    def integral(a):
        return np.expm1(a*L)/a
    return 1+iw*(integral(iw-1)-np.exp(-2*L)*integral(iw+1))/2


def sample(seed):
    # Stratification is deliberately absent. Draw one joint quartile index, then
    # conditionally uniform coordinates and transform by the exponential quantile.
    rng = np.random.default_rng(seed)
    answer = {}
    N = 2**20
    mask = np.outer(F,G)+np.outer(G,F)
    for eta in ETAS:
        counts = np.zeros((3,len(FIELDS)))
        for _ in range(16):
            size = N//16
            cell = rng.choice(16,size=size,p=(1+eta*mask.ravel())/16)
            def released(i):
                u = (i+rng.random(size))/4
                return -np.log(np.maximum(1-u,.25))
            x,y = released(cell//4),released(cell%4)
            for i,t in enumerate(WINDOWS):
                counts[i] += outputs(x,y,t,1/N)
        answer[str(eta)] = counts.tolist()
    return answer


def trial(part):
    if part.startswith("draw"):
        return sample(1907+int(part[4:]))
    _,law,n = part.split("_")
    return [integrate(int(law)-1,t,int(n)).tolist() for t in WINDOWS]


def assess(rows):
    assert len(rows)==14
    flags,panels = [],{}
    for k,t in enumerate(WINDOWS):
        a,b = [np.array([rows[f"quad_{i}_{n}"][k] for i in range(3)]) for n in (16,32)]
        sim = np.mean([[rows["draw"+str(j)][str(e)][k] for e in ETAS] for j in range(8)],axis=0)
        ref = independent(t)
        err = dict(quadrature=float(np.max(abs(a-b))),sampling=float(np.max(abs(sim-b))),
                   individual=float(np.max(abs(b[:,:6]-b[1,:6]))),
                   reference=float(abs(b[1,6]+1j*b[1,7]-ref)),
                   mean=float(np.max(abs(b[:,1]-b[:,0]-9/32))),
                   swap=float(np.max(abs(b[:,6:8]-b[:,8:10]*[1,-1]))),
                   common=float(np.max(abs(b[:,10:]-[1,0]))))
        change = np.diff(b[:,6:8],axis=0)
        if k==0:
            flags.extend(i for i,v in err.items() if v>(.0015 if i=="sampling" else 1e-10))
            if np.min(change)<=.0001:
                flags.append("contrast")
            if np.min(np.hypot(*b[:,6:8].T))<np.cos(np.pi/4):
                flags.append("visibility")
        panels[str(t)] = dict(integrals=b.tolist(),simulation=sim.tolist(),change=change.tolist(),
                               reference=[ref.real,ref.imag],errors=err)
    return panels,flags


def finish(study,files,test,assessor):
    packets, inputs = parents("observability-"+study+"-run")
    rows = {p["part"]:f["reading.json"] for p,f in packets}
    panels,flags = assessor(rows)
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_challenge."+test)
    tests = unittest.TextTestRunner().run(suite)
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(flags=flags,panels=panels,inputs=inputs,rows=rows,
             fields=FIELDS if study=="recovery" else None,tests=tests.testsRun,
             failures=[str(v[0]) for v in tests.failures+tests.errors],
             sources={f:sha(AREA/f) for f in ("recovery.py","test_challenge.py","protocols.md",
                                              "public_protocols_push.json",*files)}))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",trial(sys.argv[1]))
        verdict("diagnostic")
    else:
        finish("recovery",("capacity-review.md",),"Recovery",assess)
