"""An integer certificate for the tails of a local wave impulse."""
from fractions import Fraction as F
from math import comb,isqrt,lcm
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import modes as m, rounding as a, witness as w

HERE = w.HERE
NAME = "world-isotropy-images-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("images.md","images.py","test_images.py","rounding_results.json")
SOURCES = {**a.SOURCES,**{v:sha(HERE/v) for v in FILES},"images":sha(RECIPE)}
add,mul = w.k.add,w.k.mul
ONE,X = w.k.ONE,{(1,0,0):F(1)}
SIN2 = add((1,X),(-F(1,4),mul(X,X)))


def wave(model):
    if model!="old":
        return w.symbol(*m.inputs(model))[1]
    b = F(m.c.ALPHA)+F(1,24)
    p = [{tuple(int(i==j) for j in range(3)):F(1)} for i in range(3)]
    total = add(*[(1,x) for x in p])
    def g(x):
        return add((1,ONE),(-b,total),(F(1,24),x))
    return add(*[(1,mul(x,g(x),g(x))) for x in p])


def strip(poly,u):
    h = u+1/u
    real = add((2-h,ONE),(h/2,X))
    imag = u-1/u
    powers = [(ONE,{})]
    for _ in range(max(k[0] for k in poly)):
        v,z = powers[-1]
        powers.append((add((1,mul(v,real)),(-imag,mul(z,SIN2))),
                       add((imag,v),(1,mul(z,real)))))
    def part(i):
        return add(*[(coef,mul({(0,y,k):1},powers[x][i])) for (x,y,k),coef in poly.items()])
    return part(0),part(1)


def tensor(poly):
    n = max(max(key) for key in poly)
    b = [comb(n,j) for j in range(n+1)]
    scale = lcm(*(F(x).denominator for x in poly.values()))
    den = lcm(*b)
    q = np.zeros((n+1,)*3,dtype=object)
    for k,value in poly.items():
        q[k] = int(value*scale)*4**sum(k)
    t = np.array([[comb(i,j)*(den//b[j]) for j in range(n+1)] for i in range(n+1)],dtype=object)
    for i in range(3):
        q = np.moveaxis(np.tensordot(t,q,axes=(1,i)),0,i)
    return q,scale*den**3


def split(q,axis):
    v = q.swapaxes(axis,0)
    left,right = [],[]
    while len(v):
        left.append(v[0]*2**(len(v)-1))
        right.append(v[-1]*2**(len(v)-1))
        v = v[1:]+v[:-1]
    return np.stack(left).swapaxes(0,axis),np.stack(right[::-1]).swapaxes(0,axis)


def certify(model,u,extra):
    V,Z = strip(wave(model),u)
    T = max(F(1),F(1/m.clock(model,"native"))**2,F(m.c.SIGMA)**2)+F(1,10**12)
    v0 = V[0,0,0]
    D = T*v0*v0/4-v0+extra
    poly = add((D,V),(D*D,ONE),(-T*D/4,mul(V,V)),(-(1+D*T)/4,mul(SIN2,Z,Z)))
    q,scale = tensor(poly)
    stack = [(q,0)]
    count,depth,lower = 0,0,None
    while stack:
        z,k = stack.pop()
        count += 1
        depth = max(depth,k)
        if z.min()>=0:
            low = F(z.min(),scale*2**(k*(len(z)-1)))
            lower = min(low,lower) if lower is not None else low
        elif k>=15 or count>128 or z.max()<0:
            return dict(ok=False,count=count,depth=depth,D=str(D))
        else:
            stack.extend((v,k+1) for v in split(z,k%3))
    return dict(ok=True,count=count,depth=depth,T=str(T),D=str(D),u=str(u),lower=float(lower))


def image_error(j,N,r,u,s):
    return 6*j*s**(j-1)*u**(r-N)/(1-u**(-N))


def root_up(x):
    scale = 10**15
    return F(1+isqrt(x.numerator*scale**2//x.denominator),scale)


def padding(z,j,r,clock):
    t = (1/F(clock))**2+F(1,10**14)
    if t>F(z["T"]):
        raise ValueError("outside time enclosure")
    u,d = F(z["u"]),t*F(z["D"])
    s = root_up(1+d)+root_up(d)
    top = 6*j*s**(j-1)*u**r*10**26
    N = 8*((r+8)//8)
    while u**N-1<=top:
        N += 8
    return N,float(image_error(j,N,r,u,s))


def run(key):
    if key=="tests":
        tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_images")
        z = unittest.TextTestRunner(verbosity=2).run(tests)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    model,num,extra = key.split("-")
    z = certify(model,F(num),F(extra))
    if z["ok"]:
        z["example"] = padding(z,512,104,2.)
    return z


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    rows = {k:data[k,]["row"] for k in GRID["part"] if k!="tests"}
    best = {}
    for model in ("old","full","mean"):
        keys = [k for k,z in rows.items() if z["ok"] and k.startswith(model+"-")]
        if not keys:
            flags.append(model)
        else:
            best[model] = min(keys,key=lambda k:rows[k]["example"][0])
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,rows=rows,best=best)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = key=="tests" and not z["ok"]
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
