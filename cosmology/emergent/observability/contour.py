"""Backward boundary transport. This solver uses neither forward tangents nor energy elimination."""
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

AREA = Path(__file__).parent
W = np.pi/8
GAUSS = np.polynomial.legendre
TASKS = ["4_12_1","4_12_2","4_12_4","4_24_1","4_24_2","4_24_4","4_48_1","4_48_2","4_48_4","64_12_1","64_12_2","64_12_4","64_24_1","64_24_2","64_24_4","64_48_1","64_48_2","64_48_4"]


def sources():
    return {f:sha(AREA/f) for f in ("pilot-forecast.md","pilot_results.json","contour.py","test_contour.py")}


def boundary(n):
    z,w = GAUSS.leggauss(n)
    a = np.ones_like(z)
    return W*np.r_[z,a,-z,-a],W*np.r_[-a,z,a,-z],w


def integral(q,p,w):
    # Positive orientation in (q,p), using Legendre interpolation on each edge.
    n = len(w)
    z,_ = GAUSS.leggauss(n)
    modes = GAUSS.legvander(z,n-1)
    coeff = (modes.T@(p.reshape(4,n)*w).T)*(np.arange(n)+.5)[:,None]
    dp = modes[:,:-1]@GAUSS.legder(coeff)
    return float(np.sum(q.reshape(4,n)*dp.T*w))


def profile(j,s):
    strength = (1/42,11/168)[j]
    top = strength*32/3
    a = np.minimum(s,4-s)
    z = np.minimum(a,1.)
    value = z**5+5*z**4*(1-z)+10*z**3*(1-z)**2
    rate = np.where(s<2,1,-1)*32*30*z*z*(1-z)**2
    return top*value,top*rate


def collocation(n):
    # Integrate each nodal Lagrange basis up to each interior stage.
    z,w = GAUSS.leggauss(n)
    nodes = (z+1)/2
    rows = []
    for i,x in enumerate(nodes):
        poly = np.polynomial.Polynomial.fromroots(np.delete(nodes,i))
        rows.append(poly.integ()(nodes)/poly(x))
    return nodes,np.array(rows).T,w/2


def back(x,v,P,M,pieces):
    state = np.array([x,v,P,x*0])
    nodes,A,b = collocation(6)
    dy = -1/(32*pieces)
    for j in (1,0):
        if j==0:
            dt = 42*M/state[2]
            state[0] -= state[1]*dt
            state[3] += dt
        for step in range(4*pieces):
            K,dK = profile(j,4-(step+nodes[:,None])/pieces)
            h = state[:,None,:]
            for _ in range(12):
                a,u,p,t = h
                if p.min()<=0:
                    raise ValueError("lost monotonicity")
                # Integrate dP/dy, retaining the actual Hamiltonian work.
                inv = M/p
                f = np.array([np.broadcast_to(u*inv,K.shape[:1]+(x.size,)),
                              -K*np.sin(a)*inv,-dK*2*np.sin(.5*a)**2*inv,
                              np.broadcast_to(-inv,(len(nodes),x.size))])
                h = state[:,None,:]+dy*(A@f)
            state += dy*np.einsum("s,ksn->kn",b,f)
    return state


def solve(E,n,pieces):
    q,z,w = boundary(n)
    v = (z-q)/24
    M = 2.*E
    gap = q*0+.125
    P = q*0+M
    for i in range(18):
        x,u,p,t = back(q-gap*v,v,P,M,pieces)
        dt = 42.375-gap-t
        dP = M-p
        residual = float(max(abs(dt).max(),abs(dP).max()))
        if residual<3.e-13 or i==17:
            break
        gap += dt
        P += dP
    Y = 42.25+gap*P/M
    size = 4*(np.pi/4)*(np.pi/256)
    direct = integral(x,u,w)/size
    controller = integral(Y-42.375,P-M,w)/size
    energy = .5*u**2+p**2/(2*M)-.5*v**2-P**2/(2*M)
    return dict(probability=direct,controller=controller,identity_error=direct-2/3-controller,
                residual=residual,iterations=i+1,max_energy=float(abs(energy).max()),min_wait=float(gap.min()),
                theta_peak=float(abs(x).max()),v_peak=float(abs(u).max()),P_span=float(np.ptp(P)),
                y_span=float(np.ptp(Y)),earlier=None)


def reduce_trials():
    earlier = json.loads((AREA/"pilot_results.json").read_bytes())["details"]
    packets,ids = parents("observability-contour-run")
    flags,rows = [],{}
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        assert row["part"]==key and row["sources"]==sources()
        t = row["result"]
        rows[key] = t
        E,n,pieces = map(int,key.split("_"))
        if "lost" in t:
            flags.append(key)
            continue
        t["earlier"] = z = earlier["mid" if E==4 else "high"]["probability"]
        t["max_error"] = max(abs(z-t["probability"]),abs(z-2/3-t["controller"]),abs(t["identity_error"]),
                             t["residual"],t["max_energy"])
        if n>=24 and pieces>=2 and (t["max_error"]>1.e-9 or t["v_peak"]>=np.pi/256
                                    or t["theta_peak"]>=np.pi/4 or t["min_wait"]<0):
            flags.append(key)
    assert sorted(rows)==sorted(TASKS)
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_contour")
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(flags=flags,records=rows,inputs=ids,sources=sources(),
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        try:
            row = solve(*map(int,sys.argv[1].split("_")))
        except (ValueError,ArithmeticError) as err:
            row = dict(lost=str(err))
        evidence("reading",dict(part=sys.argv[1],result=row,sources=sources()))
        verdict("gap" if "lost" in row else "diagnostic")
    else:
        reduce_trials()
