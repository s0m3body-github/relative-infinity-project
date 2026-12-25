"""Verify the supplement with the original kit's 120-place, three-component solver.

From a review kit, run python3 -I -S check_snapshot.py. Only standard library.
No stored numerical output or proposed index lists enter these comparisons.
"""
import importlib.util
from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations
from pathlib import Path

spec = importlib.util.spec_from_file_location("calibration",Path(__file__).with_name("check.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

w,settings,d,j = m.grid(1024)
z = m.Z
ppm = R(1,10**6)
mag = {172:50,173:48,174:45,177:45,178:49}
force = R(28,100)
read = lru_cache(None)(m.observe)


def offset(i):
    return {-1: -5,0:5}.get(i-j,0)*ppm


def bound(i,n,g,l,h,t):
    # i and i+n are ranks. l and h are offsets from one nominal setting.
    upper = read(g+l,w[i]+d,t)[1]
    lower = read(g+h,w[i+n]-d,t)[0]
    return lower-upper-2*(1+t)*(m.speed(g+h)[1]-m.speed(g+l)[0])


def verify():
    m.require(j==173 and len(w)==353 and settings[j]-w[j]==2*d)
    samples = [w[172]+d,w[173],w[174]-d]
    for i,g in enumerate(settings):
        h = g+offset(i)
        m.require(h<samples[0] or h>samples[2])
        m.require(all(read(h,a,14)[2] for a in samples))
    answers = []
    for r in range(172,175):
        dist = [abs((20*w[r]*n+176)%360-180) for n in (1262,1280)]
        m.require(all(abs(x-R(1041074,100000))>R(4,100000) for x in dist))
        answers.append([int(x<R(1041074,100000)) for x in dist])
    m.require(answers==[[1,1],[0,1],[0,0]])
    print("Three identical late vectors. Future answers",answers,flush=True)
    for t,n,limit in ((10,2,3847),(12,2,3348),(14,3,8000),(20,3,8000)):
        a = min(max(bound(i,n,g,-5*ppm,5*ppm,t) for g in settings[i:i+n])
                for i in range(len(w)-n))
        m.require(10000*a>limit*z)
        print("Rank residue",t,n,a/z,flush=True)
        if n==2:
            exact = min(bound(i,1,g,offset(i),offset(i),t) for i,g in enumerate(settings))
            known = min(bound(i,1,g,q*5*ppm/8,(q+1)*5*ppm/8,t)
                        for i,g in enumerate(settings) for q in range(-8,8))
            m.require(100000*known>z*(24847 if t==10 else 20245))
            m.require(100000*exact>z*(26227 if t==10 else 20245))
            print("Example and known bank",t,exact/z,known/z,flush=True)
    labels = min(bound(i,1,g,l*ppm,h*ppm,12) for i,g in enumerate(settings)
                 for l,h in ([(-5,R(5,2)),(-R(5,2),5)] if i+1 in mag else [(-5,5)]))
    m.require(labels*100000>20125*z)
    m.require(m.PI[1]*R(84,100)**2<8*z*force)
    m.require(labels-R(4,1000)*force*z>R(20013,100000)*z)
    print("Label gap before jitter",labels/z,flush=True)
    # A universal decoder cannot give either bank in a conflicting pair the same label.
    def device(k,u):
        if k not in mag:
            return settings[k-1]
        bit = list(mag).index(k)
        return settings[k-1]+mag[k]*ppm*(2*((u>>bit)&1)-1)/10

    def close(i,x,y):
        a,b = read(x,w[i]+d,12),read(y,w[i+1]-d,12)
        return max(a[1]-b[0],b[1]-a[0])

    worst = count = 0
    for u,v in combinations(range(32),2):
        k = next(k for k in mag if device(k,u)!=device(k,v))
        if device(k,u)>device(k,v):
            u,v = v,u
        worst = max(worst,max(close(k-1,device(q,u),device(q,v)) for q in range(1,353)))
        count += 1
    m.require(count==496 and worst*100000<16172*z)
    survey = max(close(j,g-5*ppm,g+3*ppm) if i==j else close(j,g,g)
                 for i,g in enumerate(settings))
    m.require(survey*100000<19374*z)
    print("Device pairs, worst overlap width, adverse survey",count,worst/z,survey/z,flush=True)
    eps = R(423,10**8)
    base = settings[j]
    m.require([base-d,base+d]==[w[j]+d,w[j+1]-d])
    for s in (base-d,base+d):
        lo,hi = m.div(m.speed(s),m.speed(base))
        m.require(z*(1-eps)<lo<=hi<z*(1+eps))
    for g in settings:
        m.require(m.speed(g-5*ppm)[1]<(1-eps)*m.speed(g)[0])
        m.require(m.speed(g+5*ppm)[0]>(1+eps)*m.speed(g)[1])
        m.require(g==base or read(g,base,20)[2])
    m.require(2*eps*(1+21*(1+eps))<R(19,100000))
    print("PASS. Check the continuous arguments in the paper and supplement separately.")


if __name__=="__main__":
    verify()
