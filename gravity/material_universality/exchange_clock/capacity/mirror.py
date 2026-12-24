"""Gravitational mirror spectrum directly from directional exchange and streaming."""
import sys
import unittest
from itertools import product
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import ai_zeros
from rip_queue.science import evidence,verdict

ANGLES=(20,50,100,200,400)  # mrad per update
RES=(80,96,128,192,256,384,512,1024)
BOX=(14,20,28)
POWERS=(0,1,2)


def ramp(a,s,box,power):
    unit=1/(2*np.tan(a)*s*s)
    y=(np.arange(s*box)+.5)/s
    theta=a*(1+unit*y/a)**power
    if not (a>0 and max(theta)<np.pi/2):raise ValueError("outside principal branch")
    return theta,unit


def stream(theta,x):
    # Reflect both missing streams with amplitude -1.
    v=x.reshape(len(theta),2,-1)
    c=np.cos(theta)[:,None]
    t=-1j*np.sin(theta)[:,None]
    right=c*v[:,0]+t*v[:,1]
    left=c*v[:,1]+t*v[:,0]
    out=np.empty_like(v,dtype=complex)
    out[1:,0]=right[:-1]
    out[:-1,1]=left[1:]
    out[0,0]=-left[0]
    out[-1,1]=-right[-1]
    return out.reshape(x.shape)


def mode(theta,a,unit,k):
    sa=np.sin(theta)
    ca=np.cos(theta)
    def matrix(y):
        w=a+unit*y
        weight=ca/(np.sin(w)+sa)
        diagonal=weight-np.tan((w-theta)/2)
        return diagonal[1:]+diagonal[:-1],-weight[1:-1]
    def selected(y,vector=False):
        return eigh_tridiagonal(*matrix(y),select="i",select_range=(k,k),
                                eigvals_only=not vector,check_finite=False,lapack_driver="stebz")
    upper=min((1.55-a)/unit,24.)
    if selected(upper)[0]>0:upper=(1.55-a)/unit
    y=brentq(lambda z:selected(z)[0],0.,upper,xtol=2.e-11)
    w=a+unit*y
    _,eig=selected(y,True)
    v=np.r_[0.,eig[:,0],0.]
    u=(ca*v[1:]-np.cos(w)*v[:-1])/(np.sin(w)+sa)
    last=(np.cos(w)*v[-1]-ca[-1]*v[-2])/(np.sin(w)+sa[-1])
    state=np.stack([u+1j*v[:-1],-np.r_[u[1:],last]+1j*v[1:]],axis=1).ravel()
    return float(y),state/np.linalg.norm(state)


def trial(angle,s,box,power):
    a=angle/1000
    theta,unit=ramp(a,s,box,power)
    modes=[mode(theta,a,unit,k) for k in range(6)]
    vals=np.array([v for v,x in modes])
    states=np.stack([x for v,x in modes],axis=1)
    residual=np.linalg.norm(stream(theta,states)-states*np.exp(-1j*(a+unit*vals)),axis=0)
    gram=states.conj().T@states
    coord=np.repeat((np.arange(len(theta))+.5)/s,2)
    height=abs(states.conj().T@(coord[:,None]*states))
    if power:
        roots=-ai_zeros(6)[0]
        target=roots*power**(2/3)
        x13=2/(roots[2]-roots[0])**2/power**(1/3)
    else:
        target=(np.arange(1,7)*np.pi/box)**2
        x13=0.
    return dict(key=[angle,s,box,power],unit=float(unit),levels=vals.tolist(),target=target.tolist(),
                gap_error=((vals[1:]-vals[0])/(target[1:]-target[0])-1).tolist(),
                x13=float(height[0,2]),x13_error=float(height[0,2]-x13),residual=float(residual.max()),
                gram=float(np.max(abs(gram-np.eye(6)))),top_angle=float(theta[-1]))


def reduce(packets):
    todo=set(product(ANGLES,RES,BOX,POWERS))
    rows={}
    for p,f in packets:
        for a in f["mirror.json"]["cases"]:
            key=tuple(a["key"])
            if key not in todo or key[:2]!=(p["angle"],p["resolution"]):raise ValueError("invalid run")
            todo.remove(key)
            rows[key]=a
    if todo:raise ValueError("missing spectrum")
    summary={}
    for a,r in product(ANGLES,POWERS):
        high=rows[a,1024,28,r]
        def error(s,b):
            return np.array(rows[a,s,b,r]["gap_error"])
        summary[f"{a}/{r}"]=dict(gaps=high["gap_error"],x13=high["x13_error"],
                box_change=float(max(abs(error(1024,28)-error(1024,20)))),
                refinement=float(max(abs(error(1024,28)-error(512,28)))),
                worst_by_resolution=[float(max(abs(error(s,28)))) for s in RES])
    return dict(summary=summary,rows=list(rows.values()),residual=max(a["residual"] for a in rows.values()),
                gram=max(a["gram"] for a in rows.values()))


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("capacity-mirror")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_mirror
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_mirror)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("unitary")
        a,s=map(int,sys.argv[1:])
        evidence("mirror",dict(cases=[trial(a,s,b,r) for b,r in product(BOX,POWERS)]))
    verdict("diagnostic")
