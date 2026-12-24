"""Causal second-cooldown transmission line, artificial atom and driven terminal current."""
from functools import lru_cache
from itertools import product
import sys
import unittest

import numpy as np
from scipy.stats import qmc
from quantum.energy_exchange.excitation_time.transfer import microwave as m, receiver as det, voltage, cooldown
from rip_queue.science import evidence, verdict

# Node and antinode from the captions of Fig 2 and Table S1. Time in microseconds.
T = 1/(2*(7982.-7534.))
FREQ = (7799.,7605.7)
# 16 Sobol blocks per calibration and readout. The nominal row replaces the first draw.
GRID = tuple(product((0.,.125,.25,.5),range(3),("line","rabi"),range(16)))
K = np.array([0.,.1,.3,1.,3.,10.,30.,100.,300.,1000.,3000.])
OBS = (18.,-14.)
WIDTH = (1.,4.)


def parameters(i,block):
    tag = m.SETTINGS[i]
    g,h,_ = m.RATES[tag]
    dg,dh,_ = m.ERRORS[tag]
    spread = np.array([dg,dh,(.4,.7)[i]])
    z = 4*qmc.Sobol(3,seed=1926+i).random_base2(8)-2
    z[0]=0
    z = z[16*block:16*(block+1)]
    center = (6.1,8.3)[i]
    bar = (.4,.8)[i]
    rates = np.array([g,h,0.])+z*spread
    level = np.maximum(abs(z).max(axis=1),abs(rates[:,1]-.5*rates[:,0]-center)/bar)
    return np.column_stack((m.TAU*rates,level))


def waveguide(i,g,h,offset):
    M = -np.exp(-1j*m.TAU*(FREQ[i]-7534.)*T)
    k = g/(2*(1+M.real))
    return k,h-g/2,offset-k*M.imag,M


def filter_wave(x,L,frac,law,k,loss,d,M,strength):
    # Finite-volume balance with midpoint currents. All coefficients in a step
    # use the same local rate, evaluated from the state at the left endpoint.
    dt = (1-frac)*T/L
    storage = frac*T
    weight = dt/(2*storage+dt)
    a = np.zeros_like(strength,dtype=complex)
    current = a.copy()
    line = np.zeros((L,len(a)),complex)
    y = np.empty((len(x),len(a)),complex)
    D = k+loss+1j*d
    account = np.zeros_like(strength)
    for j,u in enumerate(x):
        b = j%L
        w = M*line[b]
        demand = abs(a)**2
        if law==1:
            demand += T*(u*u+abs(w)**2)
        elif law==2:
            demand += T*abs(u+w)**2
        s = 1/(1+strength*demand)
        root = np.sqrt(s*k)
        half = (a+dt/2*root*(u+w))/(1+dt/2*s*D)
        a = 2*half-a
        right = u-root*half
        y[j] = w-root*half
        if frac:
            mid = current + weight*(right-current)
            current = 2*mid-current
            line[b] = mid
            sink = abs(right-mid)**2
        else:
            line[b] = right
            sink = 0.
        account += u*u-abs(y[j])**2-2*s*loss*abs(half)**2-sink
    balance = dt*(account-(abs(line)**2).sum(axis=0))-abs(a)**2-storage*abs(current)**2
    err = float(abs(balance).max()/(dt*(x@x)))
    if not np.isfinite(y).all() or err>1.e-8:
        raise ArithmeticError("unbalanced guide")
    return y,err


@lru_cache(maxsize=2)
def control(i):
    t,ref,incident,data,fields,w,noise,*_ = det.sample(i)
    _,_,(t0,_,a),_,_ = det.reference(i)
    ref_c = voltage.centres(t,incident,w)
    def score(y):
        return dict(gaussian=voltage.centres(t,y,w)["gaussian"]-ref_c["gaussian"],
                    rms_nv=voltage.rms(y-data))
    return t,t0,a,w,data,noise,ref_c,{k:score(v) for k,v in dict(fields,measured=data).items()}


def study(i,block,frac,law,scale,L,small):
    t,t0,a,w,data,noise,base,cal = control(i)
    params = parameters(i,block)
    strength = K
    if small:
        params,strength = params[:1],K[:2]
    g,h,offset,_ = np.repeat(params,len(strength),axis=0).T
    k,loss,d,M = waveguide(i,g,h,offset)
    normal = np.sqrt(voltage.watts(a)*1.e-6/(6.62607015e-34*FREQ[i]*1.e6))
    if scale=="rabi":
        normal = m.TAU*cooldown.probe_mhz(a,i)/(2*np.sqrt(m.TAU*m.RATES[m.SETTINGS[i]][0]))
    dt = (1-frac)*T/L
    time = np.arange(-8*w,8*w,dt)
    # Bare far-detuned terminal should return the calibrated reference. Invert
    # the current response on that pulse once, before introducing the atom.
    z = time+L*dt
    x = normal*np.exp(-.5*(z/w)**2)*(1-frac*T*z/w**2)
    y,err = filter_wave(x,L,frac,law,k,loss,d,M,np.tile(strength,len(params)))
    observed = abs(y)*a/normal
    summaries = []
    for wave in observed.T:
        volts = np.interp(t-t0,time,wave)
        r = voltage.centres(t,volts,w)
        summaries.append([r["gaussian"]-base["gaussian"],r["energy"]-base["energy"],
                          voltage.rms(volts-data),voltage.rms(det.rice(volts,noise)-data)])
    return np.array(summaries),err,params,cal


def packet(index,small=False):
    frac,law,scale,block = GRID[index]
    items = []
    for i in range(2):
        fine,err,p,cal = study(i,block,frac,law,scale,8,small)
        coarse,other,_,_ = study(i,block,frac,law,scale,4,small)
        items.append((fine,max(err,other),p,cal,np.max(abs(fine-coarse),axis=0)))
    rows = []
    for idx,vals in enumerate(zip(items[0][0],items[1][0],strict=True)):
        j,r = divmod(idx,2 if small else len(K))
        pars = [item[2][j] for item in items]
        levels = [v[3] for v in pars]
        rows.append([int(16*block+j),r,float(max(levels)),*vals[0].tolist(),*vals[1].tolist()])
    return dict(block=index,config=GRID[index],rows=rows,balance=max(v[1] for v in items),
                calibrations=[v[3] for v in items],rates=[v[2].tolist() for v in items],
                change_ns=float(max(v[4][0] for v in items)),
                change_nv=float(max(v[4][2] for v in items)))


def reduce(packets):
    todo = set(range(len(GRID)))
    cases = {}
    for params,files in packets:
        i = int(params["block"])
        a = files["echo.json"]
        if (i not in todo or a["block"]!=i or list(a["config"])!=list(GRID[i]) or
                len(a["rows"])!=16*len(K)):
            raise ValueError("echo input")
        todo.remove(i)
        cases.setdefault(GRID[i][:3],[]).append(a)
    if todo:
        raise ValueError("missing lines")
    out = []
    for cfg,group in sorted(cases.items()):
        arr = np.array([r for a in group for r in a["rows"]])
        rows = []
        for j,k in enumerate(K):
            sample = arr[arr[:,1]==j]
            if sorted(sample[:,0])!=list(range(256)):
                raise ValueError("wrong pairing")
            nominal, = sample[sample[:,0]==0]
            tests = {}
            for box in (1,2):
                kept = sample[sample[:,2]<=box]
                dt = kept[:,[3,7]]-OBS
                ratio = abs(dt)/WIDTH
                tests[str(box)] = dict(n=len(kept),both=int((ratio<=2).all(axis=1).sum()),
                    each=(ratio<=2).sum(axis=0).tolist(),minimal_worst=float(np.min(ratio.max(axis=1))),
                    signed_min=dt.min(axis=0).tolist(),signed_max=dt.max(axis=0).tolist())
            rows.append(dict(coefficient=float(k),nominal=nominal.tolist(),
                         signed=(nominal[[3,7]]-OBS).tolist(),boxes=tests))
        out.append(dict(config=cfg,rows=rows,balance=max(a["balance"] for a in group),
                    change_ns=max(a["change_ns"] for a in group),
                    change_nv=max(a["change_nv"] for a in group)))
    return dict(outcomes=out,baseline=packets[0][1]["echo.json"]["calibrations"],
                observed=OBS,width=WIDTH,columns=["draw","index","level"]+
                [str(i)+"/"+key for i in FREQ for key in ("gaussian","energy","rms_nv","mean_rms_nv")])


if __name__=="__main__":
    block = sys.argv[1]
    if block=="test":
        from . import test_echo
        tests = unittest.defaultTestLoader.loadTestsFromModule(test_echo)
        if not unittest.TextTestRunner().run(tests).wasSuccessful():
            raise AssertionError("guide tests")
        evidence("preview",packet(112,True))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("progress-echo")
        evidence("echo",dict(reduce(packets),inputs=hashes))
    else:
        evidence("echo",packet(int(block)))
    verdict("diagnostic")
