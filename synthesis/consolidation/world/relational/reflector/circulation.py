"""Portable null-characteristic integrator. Inputs to the dynamics contain no hit times."""
from math import cos, exp, isfinite, pi, sin, sinh, sqrt
import numpy as np

try:
    from numba import njit
except ImportError:
    def njit(f):
        return f


@njit
def lookup(data, index, stop, s):
    if s <= data[0,0]:
        return index,0j,0.
    while index+1<=stop and data[index+1,0]<s:
        index += 1
    if index+2>stop or stop<3:
        raise ArithmeticError("noncausal interpolation")
    start = max(index-1,0)
    wave = 0j
    total = 0.
    for i in range(start,start+4):
        weight = 1.
        for j in range(start,start+4):
            if i!=j:
                weight *= (s-data[j,0])/(data[i,0]-data[j,0])
        wave += weight*complex(data[i,1],data[i,2])
        total += weight*data[i,3]
    return index,wave,total


@njit
def rate(state,f,lam):
    q,v,eta,r,t = state
    h = exp(eta)
    c = lam*v/2
    mass = 1+.5*(abs(q)**2+abs(v)**2)
    receipt = abs(f)**2/h
    return (h*v,-h*q-lam*(f+h*c),-2*(c.conjugate()*f).real/mass,h*h,h,
            abs(f+h*c)**2,abs(c)**2,receipt,t*receipt)


@njit
def add(y,k,h):
    return y[0]+h*k[0],y[1]+h*k[1],y[2]+h*k[2],y[3]+h*k[3],y[4]+h*k[4]


@njit
def advance(y,a,b,c,lam,step):
    k1 = rate(y,a,lam)
    k2 = rate(add(y,k1,.5*step),b,lam)
    k3 = rate(add(y,k2,.5*step),b,lam)
    k4 = rate(add(y,k3,step),c,lam)
    z = add(add(add(add(y,k1,step/6),k2,step/3),k3,step/3),k4,step/6)
    return (z,step*(k1[5]+2*k2[5]+2*k3[5]+k4[5])/6,
            step*(k1[6]+2*k2[6]+2*k3[6]+k4[6])/6,
            step*(k1[7]+2*k2[7]+2*k3[7]+k4[7])/6,
            step*(k1[8]+2*k2[8]+2*k3[8]+k4[8])/6)


@njit
def drive(s,width,L,scale):
    x = s-(L-width)/2
    if 0.<x<width:
        return scale*sin(pi*x/width)**2*complex(cos(x),-sin(x))
    return 0j


@njit
def solve(energy,L,g,step,windows):
    width,lam = 16*pi,sqrt(2*g)
    scale = sqrt(8*energy/(3*width))
    steps = int(55*L/step)
    history = np.empty((2,steps+1,4))
    state = [(0j,0j,0.,float(L),.5*L) for _ in range(2)]
    numbers = np.zeros(2,dtype=np.int64)
    cursor = np.zeros(2,dtype=np.int64)
    escaped = np.zeros(2)
    emitted = np.zeros(2)
    sums = np.zeros((2,3))
    records = np.empty((2,8,7))
    field = np.zeros((2,3),dtype=np.complex128)
    spent = np.zeros(2)
    me,mp,margin = 0.,0.,float(L)
    for i in range(2):
        history[i,0,0] = L
        history[i,0,1:] = 0.
    for j in range(steps):
        s = j*step
        x = min(1.,max(0.,(s+step-(L-width)/2)/width))
        de = -energy*(x-2*sin(2*pi*x)/(3*pi)+sin(4*pi*x)/(12*pi))
        dp = de
        remaining = energy+de
        for i in range(2):
            margin = min(margin,history[i,j,0]-s-step)
            if margin<=0.:
                raise ArithmeticError("update fronts intersect")
            # Sample only the past outgoing line at the opposite body.
            for k in range(3):
                u = s+k*step/2
                cursor[i],wave,spent[i] = lookup(history[i],cursor[i],j,u)
                field[1-i,k] = wave+(drive(u,width,L,scale) if i==1 else 0j)
        for i in range(2):
            old = state[i]
            z,leak,back,received,moment = advance(old,field[i,0],field[i,1],field[i,2],lam,step)
            lab = step*(abs(field[i,0])**2+4*abs(field[i,1])**2+abs(field[i,2])**2)/6
            state[i] = z
            q,v,eta,r,t = z
            # Split the integrated receipt at the recording window. Keep
            # sums local to each window to avoid subtraction of large totals.
            count = numbers[i]
            if count<8 and t>=windows[i,count]:
                portion = (windows[i,count]-old[4])/(t-old[4])
                records[i,count,0] = sums[i,0]+portion*received
                records[i,count,1] = sums[i,1]+portion*moment
                records[i,count,2] = emitted[i]+portion*back
                records[i,count,3] = escaped[i]+portion*leak
                records[i,count,4] = sums[i,2]+portion*lab
                records[i,count,5] = old[2]+portion*(eta-old[2])
                previous = .5*(abs(old[0])**2+abs(old[1])**2)
                records[i,count,6] = previous+portion*(.5*(abs(q)**2+abs(v)**2)-previous)
                numbers[i] += 1
                sums[i,0] = (1-portion)*received
                sums[i,1] = (1-portion)*moment
                sums[i,2] = (1-portion)*lab
            else:
                sums[i,0] += received
                sums[i,1] += moment
                sums[i,2] += lab
            escaped[i] += leak
            emitted[i] += back
            inward = lam*v/(2*exp(eta))
            history[i,j+1,0] = r
            history[i,j+1,1] = inward.real
            history[i,j+1,2] = inward.imag
            history[i,j+1,3] = emitted[i]
            gap = emitted[i]-spent[i]
            remaining += gap
            internal = .5*(abs(q)**2+abs(v)**2)
            de += internal+2*(1+internal)*sinh(eta/2)**2+escaped[i]+gap
            dp += (1-2*i)*((1+internal)*sinh(eta)+escaped[i]-gap)
        if not isfinite(de+dp):
            raise ArithmeticError("nonfinite balance")
        me,mp = max(me,abs(de)),max(mp,abs(dp))
        if min(numbers[0],numbers[1])==8:
            summary = [me/energy,mp/energy,margin,(escaped[0]+escaped[1])/energy,remaining/energy]
            for body in state:
                summary.append(body[2])
                summary.append(.5*(abs(body[0])**2+abs(body[1])**2))
            return records,summary
    raise ArithmeticError("incomplete clock record")


def propagate(k,length,g,resolution,windows):
    rows,summary = solve(k,float(length),float(g),1./resolution,np.array(windows).reshape(2,8))
    for side in range(2):
        for i in range(8):
            yield from (side,i,*map(float,rows[side,i,:4]))
    yield from map(float,summary)
