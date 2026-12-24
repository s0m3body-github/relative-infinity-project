"""Portable verification of the full spectral table. Standard library only, Python >= 3.10.

The default mode recomputes every integer node by propagating columns.
Use --quick to trust the node table and check all margins, winds and scalar bounds.
The analytic estimates and scattering theorem still require mathematical review.
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
import hashlib
import json
from math import factorial, isqrt
from pathlib import Path

HERE = Path(__file__).parent
S, N = 10**24, 256
K = 122588185*10**16
ONE, ZERO = (S, 0), (0, 0)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def root(x):
    k = 10**18
    m = isqrt(x.numerator*k*k//x.denominator)
    return Q(m,k), Q(m+1,k)


def exp(x):
    require(0<=x<21,'exponential domain')
    return sum(x**j/factorial(j) for j in range(21))+x**21/factorial(20)/(21-x)


def contrast():
    # Bound tan(.095), sin(.19), tan(.15) and exp from alternating or positive series.
    a,t,u = Q('.19'), Q('.095'), Q('.15')
    low = a-a**3/6
    m = (t-t**3/6)/(1-t*t/2+t**4/24)
    def below(x):
        return sum(x**k/factorial(k) for k in range(51))
    e = below(12*low)
    w = m*(e-1)/(e+1)
    near = 8*(w-w**3/3)/Q('2.4')
    far = 16*u/(1-u*u/2)/Q('2.4')/below(60*low)
    require(near>Q('.257') and far<Q('.000013'),'visibility')
    return dict(near_lower=float(near),far_upper=float(far),
                near_above_2574=near>Q('.2574'))


def add(z,w):
    return z[0]+w[0],z[1]+w[1]


def scale(z,m,n):
    return z[0]*m//n,z[1]*m//n


def prod(z,w):
    a,b = z
    x,y = w
    return (a*x-b*y)//S,(a*y+b*x)//S


def exponential(z,k=0):
    arg = scale(z,1,2**k)
    require(100*(arg[0]**2+arg[1]**2)<=121*S*S,'Taylor domain')
    y = ONE
    for degree in reversed(range(1,33)):
        y = add(ONE,scale(prod(arg,y),1,degree))
    for _ in range(k):
        y = prod(y,y)
    return y


def shape(i):
    # All required coordinates are multiples of 1/512.
    top = 2048**2
    bottom = top-i*i
    if 50*bottom<top:
        return 0
    return exponential(((-S*top)//bottom,0),6)[0]


def normalization():
    num = 2*shape(0)**2+sum((4+4*(i%2))*shape(i)**2 for i in range(1,2048))
    den = 1536*S**2
    k2 = Q(4*den,5*num)
    for sign in (-1,1):
        diff = (Q(K,S)+sign*Q('2e-7'))**2-k2*(1+sign*Q('1e-7'))
        require(sign*diff>0,'normalization')
    return dict(numerator=num,denominator=den,K=K,scale=S,verified=True)


@lru_cache(maxsize=1)
def midpoints():
    return [K*shape(i)//S for i in range(2047,0,-2)]


def packet(diagonal,off,ratio):
    # Two independent column recurrences. Reflect via bilinear column products.
    u = scale(diagonal,1,N)
    p = add(u,scale(prod(u,u),1,2))
    t = add(ONE,scale(u,1,2))
    l,m,r,s = ONE,ZERO,ZERO,ONE
    for f in midpoints():
        v = scale(off,f,N*S*ratio)
        a,b = add(ONE,scale(prod(v,v),1,2)),prod(v,t)
        d = add(a,p)
        l,m = add(prod(a,l),prod(b,m)),add(prod(b,l),prod(d,m))
        r,s = add(prod(a,r),prod(b,s)),add(prod(b,r),prod(d,s))
    return add(prod(l,l),prod(m,m)),add(prod(l,r),prod(m,s)),add(prod(r,r),prod(s,s))


def coefficients(a,h):
    arg = scale((-h,a),S,2000)
    plus,minus = exponential(arg),exponential(scale(arg,-1,1))
    cosine = scale(add(plus,minus),1,2)
    sine = scale((plus[1]-minus[1],minus[0]-plus[0]),1,2)
    diagonal = prod(scale(sine,-2,1),cosine)
    off = cosine[1],-cosine[0]
    x,y,z = packet(diagonal,off,1)
    l,m,_ = packet(diagonal,off,2)
    g = exponential(scale(diagonal,4,1),5)
    y,z = prod(g,y),prod(g,prod(g,z))
    A = add(prod(prod(l,l),x),prod(prod(m,m),z))
    B = prod(l,scale(prod(m,y),2,1))
    return [list(A),list(B)]


def rectangle(left,right,low,high):
    p = [(left,low)]
    for dx,dy,n in ((1,0,right-left),(0,1,high-low),(-1,0,right-left),(0,-1,high-low)):
        for _ in range(n):
            x,y = p[-1]
            p.append((x+dx,y+dy))
    return p


PATHS = {
    'axis': ([(0,h) for h in range(2200,-2201,-4)],-982,-831,2),
    'branch': (rectangle(190,300,45,105),-982,-831,1),
    'j13': (rectangle(225,260,55,73),-832,-831,1),
    'j15': (rectangle(230,270,76,92),-981,-980,1),
}
POINTS = sorted({p for line,_,_,_ in PATHS.values() for p in line})


def bounds():
    limits = {}
    def check(name, value, cap):
        require(value < Q(cap), name)
        limits[name] = [float(value), float(Q(cap))]
        return Q(cap)
    # e^x from either side. The routine exp is an upper bound for positive x < 21.
    def cosh(x):
        return (exp(x)+1/lower(x))/2
    def sinh(x):
        return (exp(x)-1/exp(x))/2
    def lower(x):
        return sum(x**j/factorial(j) for j in range(21))
    def atanh(x):
        return sum(x**j/j for j in range(1,20,2))+x**21/(21*(1-x*x))
    # cos(pi/16) and cos(3pi/16), bounded with nested square roots.
    lo, hi = root(Q(2))
    for j,u,v in [(13,2-hi,2-lo),(15,2+lo,2+hi)]:
        a = root((2+root(u)[0])/4)[0]
        b = root((2+root(v)[1])/4)[1]
        _, l, r, _ = PATHS['j'+str(j)]
        require(l < -1000*b < -1000*a < r, 'phase box')
    require(N==256 and S==10**24 and K==122588185*10**16,'scales')
    e = Q('2.718')
    require(lower(Q(1)) > e and exp(Q(4,3)) < Q('3.8'),'exponentials')
    scale = Q('1.9')*root(Q(8))[1]
    require(scale*(4/e)**4/4 < 7,'second derivative norm')
    require(scale*(3*(4/e)**4+4*(5/e)**5+(6/e)**6)/8 < 160,'third derivative norm')
    require(320+42*root(Q(7))[1]<432 and 1/Q('1.9')**2>Q('.27'),'density')
    check('Simpson',Q(2,81)*432/512**3+8*Q('1e-16')/Q('.27'),'1e-7')
    check('peak',Q('1.25')/e,'.5')
    check('first',Q('1.25')/2*(2/e)**2,'.34')
    check('second',Q('1.25')/4*(4/e)**4,'1.5')
    x = Q('1.1')
    r0 = Q('1.33')
    require((lower(x)-1/lower(x))/2 > r0,'tail radius')
    check('tail ratio',(lower(2*x)+1)/(lower(2*x)-1),'1.26')
    for tag,r,ratio,cap,angle in [('vertical',Q(1),Q(1),'1.061','.65'),
                                  ('tail',r0,Q('1.26'),'.78','.82')]:
        jump = check(tag+' variation',atanh(1/(2*r))+2*atanh(1/(4*r)),cap)
        phase = check(tag+' exponent',Q('1.2')*ratio/(1+root(1-1/(4*r*r))[0]),angle)
        check(tag+' rotation',cosh(jump)-1+phase**2/2,1)
    # All products are rounded downward on each coordinate in units 1/S.
    unit = Q(1,S)
    horner = check('Taylor',exp(x)*(x**33/factorial(33)+8*unit),'1e-20')
    check('squaring',3**6*(horner+20*unit)+e**(-50),'1e-16')
    check('gap',3**5*(horner+Q('1e-17')),'1e-14')
    require(Q('.19')-Q('.19')**3/6>Q('.18'),'inverse width')
    require((lower(Q('2.16'))-1)/(lower(Q('2.16'))+1)>Q('.79'),'inner tail')
    w = Q('.095')*Q('.79')
    require(8*(w-w**3/3)/Q('2.4')>Q('.24'),'near')
    require(8*Q('.16')/lower(Q('10.8'))/Q('2.4')<Q('.001'),'far')
    for tag,hh,aa,r,rho,s,co,M,M1,M2,C,growth,ds,bound in [
        ('axis','2.2','0','1.34','1.67','4.46','4.57','6','.7','3','40','0','.004','.080'),
        ('box','.105','.30','.16','1.002','.33','1.006','1','.5','2','.5','.004','.001','.001')]:
        h,a,r,rho,s,co,M,M1,M2,C,growth,ds,bound = map(Q,
            (hh,aa,r,rho,s,co,M,M1,M2,C,growth,ds,bound))
        require((a/2)**2+sinh(h/2)**2<r*r and cosh(h/2)<rho,'half angle')
        require(a*a+sinh(h)**2<s*s and cosh(h)<co,'angle')
        require(a*sinh(h/2)/4<=growth and s+rho/2<M,'generator')
        require(rho*Q('.34')<M1 and rho*Q('1.5')<M2,'derivatives')
        check(tag+' local',M2/24+M*M1/4+M**3*exp(M/N)/6,C)
        check(tag+' roundoff',rho/e*Q('2e-7')*(1+M/N)+N*Q('1e-13'),'3e-7')
        growth_factor = exp(32*growth)
        err = growth_factor*(exp(32*(C/N**2+Q('3e-7')))-1)
        second = growth_factor*((32*co+Q('2.7')*r)**2+32*s+Q('1.35')*rho)
        check(tag+' product',err+Q('1e-10'),'.025' if not a else '.0004')
        check(tag+' curvature',second,25000 if not a else 1600)
        check(tag+' interpolated',err+Q('1e-10')+ds*ds*second/8,bound)
    return limits


def certify(quick=False):
    b = bounds()
    path = HERE/'contours.json'
    data = json.loads(path.read_text())
    require(data['source']==sha(HERE/"contours.py") and data['normalization']==normalization(),'source')
    samples = {tuple(p):v for p,v in data['samples']}
    require(sorted(samples)==POINTS and len(samples)==len(data['samples']),'nodes')
    if not quick:
        for p in POINTS:
            require(samples[p]==coefficients(*p), 'node '+str(p))
    output = {}
    for name,(points,left,right,count) in PATHS.items():
        # Check winding from crossings of the positive imaginary ray, instead of the real ray.
        def val(p,q):
            a,d = samples[p]
            return tuple(1000*u+q*v for u,v in zip(a,d))
        unit = 1000*S
        axis = name=='axis'
        step = 4 if axis else 1
        limit = (80 if axis else 1)*S
        require(all(abs(a-x)+abs(h-y)==step for (a,h),(x,y) in zip(points,points[1:])),'steps')
        if axis:
            require(points[0]==(0,2200) and points[-1]==(0,-2200) and
                    all(a==0 for a,h in points),'axis')
        else:
            require(points[0]==points[-1] and all(0<a<=300 and 0<h<=105 for a,h in points),'box')
        line = [val(p,right) for p in points]
        w = 0
        for (x,y),(u,v) in zip(line,line[1:]+line[:1]):
            if x>0>=u and x*v>y*u:
                w += 1
            if u>0>=x and x*v<y*u:
                w -= 1
        require(w==count,'winding '+name)
        margin = 10**50
        for q in range(right-1,left-1,-1):
            prev,line = line,[val(p,q) for p in points]
            if axis:
                margin = min(margin,*(t[i][0] for t in (line,prev) for i in (0,-1)))
            for cell in zip(line,line[1:],prev,prev[1:]):
                x,y = zip(*cell)
                margin = min(margin,max(min(x),min(y),-max(x),-max(y)))
        require(margin>limit and margin==data['contours'][name]['minimum'],'separation')
        output[name] = dict(winding=w,minimum=margin,required=limit,scale=unit)
    return dict(archive=sha(path),bounds=b,checks=output,verified=True,
                regenerated=0 if quick else len(POINTS), visibility=contrast())


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick',action='store_true',help='skip regenerating the transfer coefficients')
    print(json.dumps(certify(parser.parse_args().quick),indent=2))
