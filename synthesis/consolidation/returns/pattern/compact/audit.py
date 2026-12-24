"""Independently check the contour margins and proof constants with rational inequalities."""
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ..continuum_audit import budget, exponential_upper as exp, require, root
from . import contours as c

HERE = Path(__file__).parent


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
        _, l, r, _ = c.PATHS['j'+str(j)]
        require(l < -1000*b < -1000*a < r, 'phase box')
    require(c.N==256 and c.S==10**24 and c.K==122588185*10**16,'scales')
    e = Q('2.718')
    budget()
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
    unit = Q(1,c.S)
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
        check(tag+' local',M2/24+M*M1/4+M**3*exp(M/c.N)/6,C)
        check(tag+' roundoff',rho/e*Q('2e-7')*(1+M/c.N)+c.N*Q('1e-13'),'3e-7')
        growth_factor = exp(32*growth)
        err = growth_factor*(exp(32*(C/c.N**2+Q('3e-7')))-1)
        second = growth_factor*((32*co+Q('2.7')*r)**2+32*s+Q('1.35')*rho)
        check(tag+' product',err+Q('1e-10'),'.025' if not a else '.0004')
        check(tag+' curvature',second,25000 if not a else 1600)
        check(tag+' interpolated',err+Q('1e-10')+ds*ds*second/8,bound)
    return limits


def certify():
    b = bounds()
    path = HERE/'contours.json'
    data = json.loads(path.read_text())
    require(data['source']==sha(Path(c.__file__)) and data['normalization']==c.normalization(),'source')
    samples = {tuple(p):v for p,v in data['samples']}
    require(sorted(samples)==c.POINTS and len(samples)==len(data['samples']),'nodes')
    output = {}
    for name,(points,left,right,count) in c.PATHS.items():
        # Check winding from crossings of the positive imaginary ray, instead of the real ray.
        def val(p,q):
            a,d = samples[p]
            return tuple(1000*u+q*v for u,v in zip(a,d))
        unit = 1000*c.S
        axis = name=='axis'
        step = 4 if axis else 1
        limit = (80 if axis else 1)*c.S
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
    return dict(archive=sha(path),bounds=b,checks=output,verified=True)


if __name__=='__main__':
    evidence('reading',certify())
    verdict('diagnostic')
