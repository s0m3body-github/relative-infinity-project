"""Additional paper checks. Only the standard library and the adjacent verify.py are used."""
from fractions import Fraction as R
import json

if __package__:
    from .verify import exp, require
else:
    from verify import exp, require


def atan_bounds(d):
    # Positive x=1/d, d>=5. Twelve terms end with a negative term.
    low = sum(R((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(12))
    return low,low+R(1,25*d**25)


def linear():
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    low,high = 16*a-4*d,16*b-4*c
    require(R('3.14159')<low<high<R('3.14160'),'Machin bounds')
    out = {}
    cutoff = R(1,50)**2
    for name,length,n in [('circle',R(2),149),('interval',R(1,8),10)]:
        u = high*length/(2*n)
        l = low*length/(2*(n-1))
        require(0<u<l<1,'sine range')
        upper = R(8,9)*(u-u**3/6+u**5/120)**2
        lower = R(8,9)*(l-l**3/6)**2
        require(upper<cutoff<lower,name)
        out[name] = dict(labels=n,bits=(n-1).bit_length(),diameter_squared_upper=float(upper),
                         cutoff_squared=float(cutoff),fewer_labels_arc_squared_lower=float(lower))
    return out


def propagation():
    out = {}
    for key,mu,C,co,s,r,c,l,pref,product,curve,combined,loose,rounded in (
        ('axis','0','40','4.57','4.46','1.34','1.67','.004','.00245','.01973303',
         '22602.395','.06494','25000','.06974'),
        ('box','.004','.5','1.006','.33','.16','1.002','.001','.0004','.00028843',
         '1223.202','.000442','1600','.000489')):
        mu,C,co,s,r,c,l,pref,product,curve,combined,loose,rounded = map(
            R,(mu,C,co,s,r,c,l,pref,product,curve,combined,loose,rounded))
        per_length = C/256**2+R('3e-7')
        prefix_error = exp(4*mu)*(exp(4*per_length)-1)
        inverse = R(1) if key=='axis' else exp(R(4))
        require(prefix_error<pref and inverse*pref<1 and inverse/(1-inverse*pref)<120,'inverse bound')
        node_error = exp(32*mu)*(exp(32*per_length)-1)+R('1e-10')
        curvature = exp(32*mu)*((32*co+R('2.7')*r)**2+32*s+R('1.35')*c)
        require(node_error<product and curvature<curve,'printed values')
        require(product+curve*l**2/8<combined,'combined')
        require(product+loose*l**2/8<rounded,'rounded')
        out[key] = dict(prefix=float(prefix_error),node=float(node_error),curvature=float(curvature),
                        printed_combination=float(product+curve*l**2/8),
                        coarse_combination=float(product+loose*l**2/8))
    return out


def evaluate():
    return dict(linear=linear(),transfer=propagation(),verified=True)


if __name__=='__main__':
    print(json.dumps(evaluate(),indent=2))
