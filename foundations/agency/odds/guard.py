"""One independent lottery between the learned program and an ordinary skipper."""
from fractions import Fraction as F

from .finance import scheduled, mix
from .table import compiler, forward


def protect(k, key, item):
    fee, copy, trust, e = map(int,k)
    m, n = map(int,key)
    a = e,m
    points = scheduled(a,(0,)*n,fee,copy,trust)
    z = mix(points,(points[0][0],points[-1][1]))[1]
    b = item["blind"][0]
    x,y = item["table"]
    def delta(row):
        return (1-z)*(row[0]-b[0])+z*(row[1]-b[1])
    if z not in (F(1,4),F(3,4)) or delta(x) or delta(y):
        return dict(protected=False,z=z,slack=[delta(x),delta(y)])
    # At w=z the mean training row must coincide with the blind equalizer.
    drift = (1-z)*x[0]+z*y[0]-b[0]
    side = int(drift > 0)
    target, policy = compiler(a,n,copy,trust,z,side,True)
    base,_ = forward(a,n,trust,policy,0)
    if base[:2] != target or delta(base) or base[3]:
        raise ArithmeticError("blind extremum")
    tilt = base[0]-b[0]
    if tilt*drift >= 0:
        return dict(protected=False,z=z,slack=[tilt,drift])
    weight = tilt/(tilt-drift)
    u,v = [tuple(weight*t+(1-weight)*s for t,s in zip(row,base)) for row in (x,y)]
    if any((1-z)*u[j]+z*v[j]!=b[j] for j in (0,1)):
        raise ArithmeticError("centering")
    d = u[0]+v[1]-u[1]-v[0]
    if d != weight*item["change"] or d <= 0:
        raise ArithmeticError("sensitivity")
    def gain(w,j):
        raw = (1-2*w+j)*u[0]+(w-j)*(v[0]+u[1])+j*v[1]-(1-w)*b[0]-w*b[1]
        if raw != d*((w-z)**2+j-w*w):
            raise ArithmeticError("coupling polynomial")
        return raw
    for i in range(17):
        w = F(i,16)
        for j in (max(0,2*w-1), w*w, (w*w+w)/2, w):
            gain(w,j)
    if gain(z,z*z) or gain(z,max(0,2*z-1)) >= 0:
        raise ArithmeticError("redraw")
    full = min(gain(F(0),F(0)),gain(F(1),F(1)))
    if full != weight*item["gain"]/3:
        raise ArithmeticError("retained fraction")
    return dict(protected=True,z=z,side=side,weight=weight,full=full,
                adverse=gain(z,max(0,2*z-1)),base=base,table=(u,v))
