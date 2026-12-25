"""Tick on local energy upcrossings without access to the prior or incident signal."""
import json
from math import exp, isfinite, pi, sin, sinh, sqrt

import numpy as np
from simulator.relational import LEFT
from .batch import HERE, run, tests
from .circulation import njit, advance, lookup, drive

ARCHIVE = HERE.parent/"exchange-results.json"
FILES = [ARCHIVE,HERE/"counter-protocol.md",HERE/"counter-push.json",HERE/"test_counter.py",
         HERE/"circulation.py","simulator/relational.py",HERE/"mirror-returns.json",
         HERE/"mirror-flux.json"]
TRIALS = {f"L{L}-g{g:g}":(L,g) for L in (128,512) for g in (0.,.25,1.,16.,64.)}
LEVELS = ("low","primary","high")


@njit
def cross(a,b,active,high):
    threshold = high/10 if active else high
    if (active and a>threshold>=b) or (not active and a<threshold<=b):
        return (threshold-a)/(b-a)
    return -1.


@njit
def record(L,g,resolution):
    step = 1./resolution
    k,width,lam = .01,16*pi,sqrt(2*g)
    scale = sqrt(8*k/(3*width))
    steps = int(38*L*resolution)
    history = np.empty((2,steps+1,4))
    state = [(0j,0j,0.,float(L),0.) for _ in range(2)]
    cursor = np.zeros(2,dtype=np.int64)
    escaped = np.zeros(2)
    emitted = np.zeros(2)
    field = np.zeros((2,3),dtype=np.complex128)
    spent = np.zeros(2)
    active = np.zeros(3,dtype=np.bool_)
    levels = (2.5e-8,1.e-7,4.e-7)
    events = [(0,0.,False)]
    previous = me = mp = peak = 0.
    for i in range(2):
        history[i,0,0] = L
        history[i,0,1:] = 0.
    for j in range(steps):
        s = j*step
        x = min(1.,max(0.,(s+step-(L-width)/2)/width))
        de = -k*(x-2*sin(2*pi*x)/(3*pi)+sin(4*pi*x)/(12*pi))
        dp = de
        for i in range(2):
            if history[i,j,0]<=s+step:
                raise ArithmeticError("overlapping fronts")
            for m in range(3):
                u = s+m*step/2
                cursor[i],wave,spent[i] = lookup(history[i],cursor[i],j,u)
                field[1-i,m] = wave+(drive(u,width,L,scale) if i==1 else 0j)
        for i in range(2):
            old = state[i]
            z,leak,back,_,_ = advance(old,field[i,0],field[i,1],field[i,2],lam,step)
            state[i] = z
            q,v,eta,r,t = z
            internal = .5*(abs(q)**2+abs(v)**2)
            if i==1:
                peak = max(peak,internal)
                for m in range(3):
                    a = cross(previous,internal,active[m],levels[m])
                    when = old[4]+a*(t-old[4])
                    if a>=0. and when<=38*L:
                        active[m] = not active[m]
                        events.append((m,when/L,active[m]))
                previous = internal
            emitted[i] += back
            escaped[i] += leak
            inward = lam*v/(2*exp(eta))
            history[i,j+1,0] = r
            history[i,j+1,1] = inward.real
            history[i,j+1,2] = inward.imag
            history[i,j+1,3] = emitted[i]
            gap = emitted[i]-spent[i]
            de += internal+2*(1+internal)*sinh(eta/2)**2+escaped[i]+gap
            dp += (1-2*i)*((1+internal)*sinh(eta)+escaped[i]-gap)
        if not isfinite(de+dp):
            raise ArithmeticError("nonfinite balance")
        me,mp = max(me,abs(de)),max(mp,abs(dp))
        if state[1][4]>=38*L:
            return events[1:],me/k,mp/k,peak
    raise ArithmeticError("counter deadline")


def observe(L,g,resolution):
    events,de,dp,peak = record(float(L),float(g),resolution)
    data = {}
    for i,name in enumerate(LEVELS):
        ticks = [t for m,t,up in events if m==i and up]
        resets = [t for m,t,up in events if m==i and not up]
        data[name] = dict(ticks=ticks,resets=resets,open=len(ticks)>len(resets))
    return dict(events=data,energy_error=de,momentum_error=dp,peak=peak,resolution=resolution)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_counter")
    L,g = TRIALS[part]
    n = 512 if g==64 else 128
    a,b = observe(L,g,n),observe(L,g,2*n)
    flags = []
    if max(z[k] for z in (a,b) for k in ("energy_error","momentum_error"))>=1.e-5:
        flags.append("balance")
    delta = 0.
    for name in LEVELS:
        for key in ("ticks","resets"):
            c,d = [z["events"][name][key] for z in (a,b)]
            if len(c)!=len(d):
                flags.append([name,key,"different counts"])
            else:
                delta = max([delta]+[abs(t-u) for t,u in zip(c,d)])
    if delta>=1.e-4:
        flags.append("timing")
    return dict(coarse=a,fine=b,delta=delta,flags=flags)


def review(rows):
    # Only the review sees the earlier contacts.
    old = json.loads(ARCHIVE.read_bytes())["results"]["mass1-e2"]["history"]
    clock = [h["left"]/LEFT for h in old if h["side"]==0]
    target = np.diff(clock)
    flags,summary = [],{}
    for key,(L,g) in TRIALS.items():
        events = rows[key]["fine"]["events"]
        counts = [len(events[name]["ticks"]) for name in LEVELS]
        errors = [(np.diff(events[name]["ticks"])/target-1).tolist() if count==8 else None
                  for name,count in zip(LEVELS,counts)]
        summary[key] = dict(counts=counts,signed_intervals=errors,
                            maximum=[max(map(abs,e)) if e else None for e in errors])
        if (g==0 and any(counts)) or (g==.25 and counts[1]>=8):
            flags.append(key+" count")
        if g==64 and L==512 and (counts[1]!=8 or summary[key]["maximum"][1]>=.02):
            flags.append(key+" transfer")
    return dict(levels=LEVELS,reference=target.tolist(),cases=summary,
                timing_refinement=max(rows[p]["delta"] for p in TRIALS),
                maxima={k:max(rows[p][mesh][k] for p in TRIALS for mesh in ("coarse","fine"))
                        for k in ("energy_error","momentum_error")},flags=flags)


if __name__=="__main__":
    run("mirror-counter",(*TRIALS,"tests"),FILES,evaluate,review)
