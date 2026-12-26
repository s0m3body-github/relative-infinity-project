"""A weak external field for the Relative Infinity two-scalar reference.

Run python3 RI_stress_check.py with NumPy and SciPy. Optional --csv FILE writes
new scan rows. No network, input data or project modules are used.

Conventions and scope are given in RI_stress_note.pdf. The tensor uses the
continuum contact-bubble truncation, minimal coupling, and metric (+,-).
The spatial test is a specified conformal-source prescription. It is an
additional hypothesis, not a reconstruction of a project gravity solver.

References: Batiz and Gross, nucl-th/9803053 and nucl-th/9908050.
Regulator definitions: github.com/s0m3body-github/relative-infinity-project
quantum/electron_current/radiation/moving/transport/derivation.md.
"""
import argparse
import csv
from math import cosh, sinh, pi, sqrt, cos, sin
from functools import lru_cache

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre

M1, M2, M = .2, .8, .98
ALPHA = .14744485991091
AG = .00039730314852143
ETA = np.diag([1.,-1.])


def check(test,msg):
    if not test:
        raise ArithmeticError(msg)


def integrate(f):
    return quad(f,0.,1.,epsabs=2.e-12,epsrel=5.e-13,limit=250)[0]/(4*pi)


def delta(z,a=M1,b=M2):
    return z*a*a+(1-z)*b*b-z*(1-z)*M*M


PI0 = integrate(lambda z: 1/delta(z))
N0 = integrate(lambda z: z*(1-z)/delta(z)**2)
CONTACT = PI0/N0


@lru_cache(None)
def rule(n):
    x,w=roots_legendre(n)
    return (x+1)/2,w/2


def triangles(Q,n=256,rapidity=0.):
    """Two active scalar insertions with the loop energy and momentum integrated.
    External states use relativistic normalization. T is the complete tensor.
    Both time and spatial entries are built before testing transversality.
    """
    t,w=rule(n)
    z=t[:,None]
    u=t[None,:]
    weights=w[:,None]*w[None,:]/(4*pi*N0)
    E=sqrt(M*M+Q*Q/4)
    p=E*np.array([cosh(rapidity),sinh(rapidity)])
    q=Q*np.array([sinh(rapidity),cosh(rapidity)])
    raw=np.zeros((2,2))
    masses=total=charge=positive=0.
    for i,(a,b) in enumerate(((M1,M2),(M2,M1))):
        den=delta(z,a,b)+Q*Q*z*z*u*(1-u)
        H=weights*z/den**2
        I=float(np.sum(H))
        masses+=a*a*I
        total+=I
        if i==0:
            charge=float(np.sum(H*(1-z)))
        # Shift the spectator integration momentum in a covariant triangle.
        # Its quadratic terms in the numerator cancel by d=2 symmetry.
        left=[(1-z)*p[j]-(1+z*(2*u-1))*q[j]/2 for j in range(2)]
        right=[left[j]+q[j] for j in range(2)]
        prod=left[0]*right[0]-left[1]*right[1]
        for j in range(2):
            for k in range(2):
                v=left[j]*right[k]+left[k]*right[j]-ETA[j,k]*(prod-a*a)
                raw[j,k]+=np.sum(v*H)
        positive+=float(np.sum(H*((1-z)**2+Q*Q*z*z*(2*u-1)**2/(4*E*E))))
    T=raw-CONTACT*ETA
    G=(masses-CONTACT)/(E*E)
    shifted=T+.5*total*(np.outer(q,q)+Q*Q*ETA)
    Ghalf=G+Q*Q*total/(4*E*E)
    error=max(np.max(np.abs(T-2*G*np.outer(p,p))),
              np.max(np.abs(shifted-2*Ghalf*np.outer(p,p))),
              abs(positive-Ghalf),np.max(np.abs(q@ETA@T)))
    return dict(G=G,Ghalf=Ghalf,charge=charge,stress=T[1,1],
                free_stress=raw[1,1],error=float(error),E=E)


def after_energy(a,ap,b,e2):
    """Stable difference quotient in the active squared energy.

    (F(a)-F(ap))/(ap^2-a^2), F(a)=(1/a+1/b)/(2*((a+b)^2-e2)).
    This expression has no coincident-energy singularity.
    """
    W=(a+b)**2-e2
    Wp=(ap+b)**2-e2
    return (1/(2*a*ap*(a+ap)*W)
            +(.5/ap+.5/b)*(a+ap+2*b)/((a+ap)*W*Wp))


def real_line(Q):
    """Independent integral over spectator spatial momentum, in the Breit frame."""
    p=Q/2
    e2=M*M+p*p
    def insertion(m,ms):
        def f(k):
            a=sqrt(m*m+(k+p)**2)
            ap=sqrt(m*m+(k-p)**2)
            b=sqrt(ms*ms+k*k)
            return after_energy(a,ap,b,e2)
        return quad(f,0.,np.inf,epsabs=2.e-11,epsrel=3.e-13,limit=300)[0]/pi
    return ((M1*M1*insertion(M1,M2)+M2*M2*insertion(M2,M1)-PI0)/(N0*e2))


def leading_cutoff():
    """The h^2 coefficient of the rest bubble, evaluated after subtraction."""
    def f(t):
        s=sin(t/2)
        x=s*s
        L=2*s*(1+x/6+3*x*x/40)
        v=cos(t/2)*(1+x/2+3*x*x/8)
        # 1-v from (1-v^2)/(1+v), avoiding cancellation at the origin.
        om=x**3*(5/8+15*x/64+9*x*x/64)/(1+v)
        return (om-2*ALPHA*x**3+ALPHA**2*x**6)/L**3 if t else 0.
    edge=2*(1+1/6+3/40)
    return (quad(f,0,pi,epsabs=1.e-14)[0]-1/(2*edge**2))/(4*pi)


C = leading_cutoff()


class Lattice:
    """Static conformal deformation at fixed coordinate pitch.

    Both squared masses and each local lambda scale by exp(2 sigma).
    The filter acts on the neutral field. The hopping operator between
    lambda factors and the filter are kept in coordinate units.
    """
    def __init__(self,inv,density):
        self.h=h=1/inv
        size=inv*density
        self.k=k=(np.arange(size)+.5-size/2)*(2*pi/density)
        self.gk2=self.g(k)**2
        a=self.band(k,M1)
        self.b=b=self.band(k,M2)
        self.lam=1/self.avg(self.gk2*(.5/a+.5/b)/((a+b)**2-M*M))

    def avg(self,x):
        return float(np.mean(x))/self.h

    def g(self,p):
        return 1-ALPHA*np.sin(self.h*p/2)**6

    def band(self,p,m):
        s=np.sin(self.h*p/2)
        K=2*s*(1+s*s/6+3*s**4/40)/self.h
        return np.sqrt(m*m+K*K)

    def evaluate(self,Q):
        h,k,lam=self.h,self.k,self.lam
        P=Q/2
        B=AG*h**4*(2*sin(h*P/2)/h)**2
        J=1/(lam-lam*lam*B)
        a=self.band(P-k,M1)
        b=self.b
        d2=(a+b)**2
        weight=self.gk2*(.5/a+.5/b)
        e2=brentq(lambda x:self.avg(weight/(d2-x))-J,
                  0,np.min(d2)-1.e-10,xtol=1.e-15,rtol=1.e-15)
        N=self.avg(weight/(d2-e2)**2)
        def term(m,ms,filt):
            return self.avg(filt*after_energy(self.band(-P-k,m),
                      self.band(P-k,m),self.band(k,ms),e2))
        i1=term(M1,M2,self.gk2)
        i2=term(M2,M1,self.g(-P-k)*self.g(P-k))
        # Vary both endpoint lambda factors of the spatial hop.
        contact=lam*(1-2*lam*B)*J*J
        numerator=M1*M1*i1+M2*M2*i2-contact
        return (numerator/(e2*N),(numerator+C*h*h)/(e2*N),e2,N)


def main():
    parser=argparse.ArgumentParser(description='Reproduce the weak-source checks')
    parser.add_argument('--csv',help='write a new CSV, refusing to overwrite')
    args=parser.parse_args()
    print('Pi, N, Pi/N, C_g:',PI0,N0,CONTACT,C)
    root=brentq(real_line,2.,3.,xtol=1.e-14)
    print('Spatial integral root: %.12f'%root)
    for n in (64,128,192,256,320):
        r=brentq(lambda q:triangles(q,n)['G'],2.,3.,xtol=1.e-13)
        print('Gauss order %d root %.12f stress error %.4g'%
              (n,r,abs(triangles(r,n)['stress'])))
        if n>=192:
            check(abs(root-r)<2.e-10,'root disagreement')
    qs=(0.,.2,.5,1.,2.,2.5,root,2.65,3.)
    print('Q  minimal  xi=1/2  charge  E*G  E*Ghalf')
    refs={}
    worst_tensor=worst_pair=0.
    for Q in qs:
        t=triangles(Q,320)
        refs[Q]=real_line(Q)
        worst_pair=max(worst_pair,abs(refs[Q]-t['G']))
        for eta in [0.,.4,-.8]:
            test=triangles(Q,320,eta)
            worst_tensor=max(worst_tensor,test['error'])
        check(t['Ghalf']>0,'improved sign')
        print('%.9f %.11f %.11f %.11f %.11f %.11f'%
             (Q,t['G'],t['Ghalf'],t['charge'],t['E']*t['G'],t['E']*t['Ghalf']))
    print('Maximum tensor check residual',worst_tensor)
    print('Maximum difference, two continuum integrations',worst_pair)
    check(worst_tensor<2.e-9 and worst_pair<1.e-10,'continuum comparisons')
    check(abs(refs[0.]-1)<2.e-12,'normalization')
    print('At the root, T11 without the interaction',triangles(root,320)['free_stress'])
    print('Pitch  raw root  matched root  [1/lambda-Pi]/h^2  stability bound')
    rows=[]
    worst_grid=0.
    for inv in (4,8,16,32,64):
        lo,hi=Lattice(inv,512),Lattice(inv,1024)
        coef=(1/hi.lam-PI0)*inv**2
        roots=[brentq(lambda q:hi.evaluate(q)[j],2.55,2.65,xtol=1.e-13)
               for j in (0,1)]
        # A sufficient static-field positivity bound for the bare model.
        a,b=hi.band(hi.k,M1),hi.b
        zero=hi.avg(hi.gk2*(.5/a+.5/b)/(a+b)**2)
        amplitude=float(-np.log(hi.lam*zero)/5)
        check(amplitude>0.4,'zero-energy margin')
        print('1/%d %.12f %.12f %.11g %.9f'%(inv,*roots,coef,amplitude))
        for Q in qs:
            raw,matched,e2,N=hi.evaluate(Q)
            coarse=lo.evaluate(Q)
            change=max(abs(coarse[0]-raw),abs(coarse[1]-matched))
            worst_grid=max(change,worst_grid)
            rows.append(dict(inv_pitch=inv,Q=Q,continuum=refs[Q],bare=raw,
                             matched=matched,bare_error=raw-refs[Q],
                             matched_error=matched-refs[Q],grid_change=change,
                             pole_E2=e2,norm=N,rest_inverse_coupling=1/hi.lam,
                             bare_root=roots[0],matched_root=roots[1],
                             bare_static_bound=amplitude))
    check(worst_grid<2.e-10,'zone grid disagreement')
    print('Maximum lattice grid change',worst_grid)
    slope=(real_line(root+1.e-5)-real_line(root-1.e-5))/2.e-5
    print('Predicted leading root shift / h^2',C/((M*M+root*root/4)*N0*slope))
    print('Last root shift / h^2',(roots[0]-root)*inv**2)
    if args.csv:
        with open(args.csv,'x',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    print('PASS. Floating-point reduced linear response. No finite-field run.')


if __name__=='__main__':
    main()

