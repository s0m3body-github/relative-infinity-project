"""Post hoc diagnosis using local Taylor coefficients, with no spatial mesh or time stepping."""
import json
import math
from pathlib import Path
import unittest
import numpy as np
from rip_queue.science import evidence,verdict
from rip_queue.data import sha

AREA=Path(__file__).parent


def read():
    return json.loads((AREA/"matched_results.json").read_bytes())["panels"]


def quotient(a,b):
    # Coefficients in ascending powers with unequal leading units permitted.
    q = np.zeros_like(a)
    for k in range(len(q)):
        q[k] = (a[k]-np.dot(b[1:k+1],q[:k][::-1]))/b[0]
    return q


def rate(a,L,delta,lam,degree=16,dtype=np.clongdouble):
    """Ordinary power series. Normalize both ports by W(0) before the cubic."""
    size = degree+2
    fact = np.asarray([math.factorial(j) for j in range(size)],dtype=dtype)
    powers = np.arange(size)
    even = powers%2==0
    a = dtype(a)
    b = 2*(1-np.cos(a))
    s = np.sin(a)
    den = (s**powers/fact)*np.where(even,1,-1j*np.tan(a/2))
    tan = (dtype(1/L)**powers)/fact
    mass = delta*quotient(tan*(~even),tan*even)
    mass[0] += 1
    z = np.zeros((2,size,size),dtype=dtype)
    v = np.zeros_like(z)
    z[0,0] = quotient((powers==0).astype(dtype),den)
    z[1,0] = z[0,0].conj()
    for j in range(size-1):
        # z[port,j,k] is the coefficient of t**j x**k.
        stop = size-j-1
        for p in (0,1):
            v[p,j,:stop] = sum(np.convolve(z[p,i],z[p,j-i].conj())[:stop] for i in range(j+1))
        for p,direction in enumerate((-1,1)):
            derivative = z[p,j,1:stop+1]*powers[1:stop+1]
            cross = np.convolve(mass,z[1-p,j])[:stop]
            cubic = sum(np.convolve(z[p,j-i],lam*v[p,i]+(1-lam)*v[1-p,i])[:stop]
                        for i in range(j+1))
            z[p,j+1,:stop] = (direction*derivative-1j*cross+1j*b*cubic)/(j+1)
    port = z[:,:,0].sum(axis=0)
    return -quotient(powers[1:]*port[1:],port).imag/np.cos(a).real


def diagnosis(panels):
    rows = {}
    for case in ("primary","reverse","half","thin","local","wide","far"):
        p = panels[case]
        a,L = p["angle"],{"local":1.,"far":4.}.get(case,2.)
        delta = {"half":.02,"reverse":-.04}.get(case,.04)
        def coefficients(typ):
            return rate(a,L,delta,1/3,dtype=typ)-rate(a,L,delta,0.,dtype=typ)
        c = coefficients(np.clongdouble)
        double = coefficients(np.complex128)
        samples = {}
        for j in (2,4,8,16):
            t = j/64
            y,u = (p["y"][k][j] for k in ("signed","errors"))
            terms = {}
            for d in (4,6,8,12,16):
                value = float(np.polynomial.polynomial.polyval(t,c[:d+1]))
                terms[str(d)] = dict(value=value,error=value-y,scaled=value/t**4)
            samples[str(j)] = dict(y=y,U=u,observed=y/t**4,terms=terms)
        rows[case] = dict(coefficients=list(map(float,c)),double_change=float(max(abs(c-double))),
            analytic=-2*(1-math.cos(a))*(delta/L)**2/(9*math.cos(a)),samples=samples)
    return rows


def instrumentation(p):
    # Hypothetical length and group velocity. These are engineering targets.
    length=1.e-3
    speed=2.e8
    period=length/speed
    hz=math.cos(.85)/(2*math.pi*period)
    x,y=p["X"],p["y"]
    eps_x,eps_y=1.e-6*length,1.e-4*hz
    for_scale = dict(length_m=length,speed=speed,time_s=period,sample_s=period/64,
        frequency_Hz=hz,clock_tolerance_Hz=eps_y,position_tolerance_m=eps_x,
        max_position_m=x["D"]*length,max_rate_Hz=y["D"]*hz,
        first_position_s=period*x["first_certain"]/64,
        numerical_position_m=x["U"]*length,numerical_rate_Hz=y["U"]*hz,
        rate_margin_Hz=2*eps_y-(y["D"]+y["U"])*hz,
        position_margin_m=(x["D"]-x["U"])*length-2*eps_x,
        pulse_length_m=2*length,switch_change_per_m=.04/length,
        shift_at_first_m=x["signed"][18]*length,
        max_timing_fs=1e15*period*1e-4,absolute_phase_rad=2*math.pi*eps_y*period/64)
    # Anchor rates in lab.md. Hours and consumables are explicit planning assumptions.
    rates = {"academic":(30,30,70,45),"industrial":(120,120,175,180)}
    costs = {}
    for name,(laser,spec,assist,training) in rates.items():
        bench=40*(laser+spec)+20*assist+training
        costs[name]=dict(bench=bench,pilot=bench+5000+160*100,
                         fabrication_scenario=bench+5000+160*100+34320)
    return dict(design=for_scale,USD=costs)


if __name__=="__main__":
    panels=read()
    tests=unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_series"))
    evidence("summary",dict(sources={k:sha(AREA/k) for k in
        ("series.py","test_series.py","matched_results.json","clock-forecast.md")},
        tests=tests.testsRun,failures=[str(v[0]) for v in tests.failures+tests.errors],
        series=diagnosis(panels),lab=instrumentation(panels["primary"])))
    verdict("diagnostic" if tests.wasSuccessful() else "gap")
