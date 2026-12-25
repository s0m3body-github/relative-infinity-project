"""Moving bound-pair checks for Relative Infinity, December 2026.

Python 3.10+ with NumPy and SciPy. Run python3 RI_binding_check.py
Optional CSV of the 120 moving configurations: python3 RI_binding_check.py --csv scan.csv
No data download or project code. Uses floating point, not interval arithmetic.

Reference definitions:
 * Relative Infinity, quantum/electron_current/radiation/moving/bound.md
   checkpoint 54da7d9a8c597129540eabc90783006117f08a58.
 * Z. Batiz, F. Gross, arXiv:nucl-th/9803053, sections II and IV.
   The sign of our pole integral is chosen positive below threshold.
 * See RI_binding_note.pdf for the hypotheses, derivation and limitations.

The 1D spatial regulator in this check uses K = 2 sin(hp/2)(1+c sin^2(hp/2))/h.
Both constituents use this K. The zone integral with dk/(2 pi) is mean/h.
The old contact instead uses a normalized zone average (mean).
"""
from argparse import ArgumentParser
import csv
from math import cos, sin, pi, sqrt
from typing import NamedTuple

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import roots_legendre


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def near(x, y, tol, name):
    check(abs(x-y) < tol, f'{name}: {x} vs {y}')


class Band(NamedTuple):
    energy: np.ndarray
    velocity: np.ndarray
    curvature: np.ndarray


class Model:
    def __init__(self, inv_h=16, c=1/6, density=1024, m1=.2, m2=.8, binding=.02):
        self.h, self.c, self.n = 1/inv_h, c, inv_h*density
        self.k = (np.arange(self.n)+.5-self.n/2)*(2*pi/density)
        self.m = np.array([m1,m2])
        self.M = m1+m2-binding
        self.spectator = self.band(self.k, m2).energy

    def symbol(self,p):
        s = np.sin(self.h*p/2)
        return (2/self.h)*s*(1+self.c*s*s)

    def band(self,p,m):
        s = np.sin(self.h*p/2)
        K = (2/self.h)*s*(1+self.c*s*s)
        kp = np.cos(self.h*p/2)*(1+3*self.c*s*s)
        kpp = (self.h/2)*s*((6*self.c-1)-9*self.c*s*s)
        e = np.sqrt(m*m + K*K)
        v = K*kp/e
        return Band(e,v,(K*kpp+kp*kp-v*v)/e)

    def target(self,P):
        return sqrt(self.M**2 + self.symbol(P)**2)

    def bands(self,P,dm=(0.,0.)):
        a = self.band(P-self.k, self.m[0]+dm[0]).energy
        b = self.spectator if dm[1]==0 else self.band(self.k,self.m[1]+dm[1]).energy
        return a,b

    def kernel(self,P,form='full',dm=(0.,0.),held=None):
        a,b = self.bands(P,dm)
        d = a+b
        if form=='forward':
            return d,1/(4*a*b)
        check(form=='full','kernel')
        return d*d, (1/a+1/b)/2 if held is None else held

    @staticmethod
    def pole(band,weight,level):
        # The secular sum increases strictly below the free threshold.
        def residual(u):
            return np.mean(weight/(band-u))-level
        upper = np.nextafter(np.min(band),0.)
        check(residual(0.) < 0 < residual(upper), 'no positive subthreshold root')
        return brentq(residual,0.,upper,xtol=5.e-16,rtol=1.e-15)

    def calibration(self,form='full'):
        band,weight = self.kernel(0.,form)
        pole0 = self.M if form=='forward' else self.M**2
        # The calibration is the zone mean. lambda = h / calibration.
        return np.mean(weight/(band-pole0))

    def solve(self,P,level,form='full',dm=(0.,0.),freeze=False):
        held = self.kernel(P)[1] if freeze else None
        band,weight = self.kernel(P,form,dm,held)
        u = self.pole(band,weight,level)
        return float(u) if form=='forward' else sqrt(u)

    def probes(self,P,E,form='full',freeze=False):
        # Fixed bare coupling. The frozen control omits the variation of f.
        a,b = self.bands(P)
        d = a+b
        if form=='forward':
            w = d-E
            z = 1/(4*a*b*w*w)
            return np.array([np.sum(z*m/x*(1+w/x))/np.sum(z)
                             for m,x in zip(self.m,(a,b))])
        w = d*d-E*E
        z = (1/a+1/b)/(2*w*w)
        out = []
        for m,x in zip(self.m,(a,b)):
            t = d*z*m/x
            if not freeze:
                t = t + m/(4*x**3*w)
            out.append(np.sum(t)/(E*np.sum(z)))
        return np.array(out)

    def experiment(self,P,form='full',freeze=False):
        level = self.calibration(form)
        E = self.solve(P,level,form)
        rates = self.probes(P,E,form,freeze)/self.probes(0.,self.M,form,freeze)
        return E, float(rates[0]), float(rates[1])

    def binding_rate(self,P,E):
        # dE/dlambda = -1/(2 E lambda^2 N) for N = partial_{E^2} Pi.
        def norm(p,e):
            band,weight = self.kernel(p)
            return np.mean(weight/(band-e*e)**2)
        return self.M/E*norm(0.,self.M)/norm(P,E)

    def contact(self,P,E):
        a,v,t = self.band(P-self.k,self.m[0])
        b = self.spectator
        w = 1/(a+b-E)
        z = w*w/np.mean(w*w)
        rates = np.array([np.mean(z*m/x) for m,x in zip(self.m,(a,b))])
        return (1/np.mean(w),rates,np.mean(z*(t-2*w*v*v)),
                np.mean(w)**2/np.mean(w*w),np.mean(z*v))

    def old_models(self,P):
        g0,r0,A,Z,_ = self.contact(0.,self.M)
        L = (1/self.M-A)/(self.h**2*Z)
        target = self.target(P)
        g_fit = self.contact(P,target)[0]
        a,b = self.bands(P)
        rows = {}
        for name,g in [('constant',g0),('hop',g0-L*(1-cos(self.h*P))),
                       ('fit',g_fit)]:
            E = self.pole(a+b,1.,1/g)
            _,r,_,z,v = self.contact(P,E)
            if name=='hop':
                v += L*self.h*sin(self.h*P)*z
            if name=='fit':
                # Defined for the entire curve. It is held under mass changes.
                v = float(self.band(P,self.M).velocity)
                near(E,target,2e-13,'fitted energy')
            rows[name] = (float(E),*map(float,r/r0),float(v),float(g))
        return rows

    def breit(self,Q):
        # Initial and final total momentum -Q/2 and Q/2, equal energy.
        # The time component is normalized by the pole derivative.
        P = Q/2
        E = self.solve(P,self.calibration())
        a,b = self.bands(-P)
        ap,_ = self.bands(P)
        D,Dp = a+b,ap+b
        W,Wp = D*D-E*E,Dp*Dp-E*E
        f2,f2p = (1/a+1/b)/2,(1/ap+1/b)/2
        norm = sqrt(np.mean(f2/W**2)*np.mean(f2p/Wp**2))
        overlap = np.mean(np.sqrt(f2*f2p)/(W*Wp))/norm
        time_vertex = np.mean((D+Dp)/(2*b*(a+ap)*W*Wp))/norm
        return float(overlap),float(time_vertex)


def contact_limit(M=.98,m1=.2,m2=.8):
    # Continuum limit of the fitted contact's normalized mass responses.
    # The norm uses w^2 and converges. The unrenormalized integral of w
    # itself is logarithmically divergent and is never used here.
    def derivatives(P):
        E = sqrt(M*M+P*P)
        def integrate(i):
            def weight(k):
                a = sqrt(m1*m1+(P-k)**2)
                b = sqrt(m2*m2+k*k)
                return (1.,m1/a,m2/b)[i]/(a+b-E)**2
            y,err = quad(weight,-np.inf,np.inf,epsabs=1.e-12,epsrel=2.e-13)
            check(err < 1.e-7,'real-line integration')
            return y
        return np.array([integrate(i) for i in [1,2]])/integrate(0)
    return derivatives(1.)/derivatives(0.)


def continuum(Q,m1=.2,m2=.8,M=.98,n=192):
    # Independent Feynman parameters, normalized scalar triangle, eqs. 4.9-11.
    x,w = roots_legendre(n)
    z = ((x+1)/2)[:,None]
    w = w/2
    alpha = z*m1**2+(1-z)*m2**2-z*(1-z)*M**2
    denom = alpha+Q**2*z*z*(1-x*x)[None,:]/4
    num = np.sum(w[:,None]*w[None,:]*z*(1-z)/(denom**2))
    den = np.sum(w[:,None]*z*(1-z)/(alpha**2))
    coupling = 4*pi/np.sum(w[:,None]/alpha)
    return float(coupling),float(num/den)


def derivative_audit(mod):
    # Independently re-solve perturbed masses with the rest coupling fixed.
    eps = 2.e-5
    worst = 0.
    for form,freeze in [('full',False),('full',True),('forward',False)]:
        level = mod.calibration(form)
        for P in [0.,1.]:
            E = mod.solve(P,level,form)
            exact = mod.probes(P,E,form,freeze)
            for i in [0,1]:
                def changed(j):
                    dm = (j*eps,0.) if i==0 else (0.,j*eps)
                    return mod.solve(P,level,form,dm,freeze)
                deriv = (changed(-2)-8*changed(-1)+8*changed(1)-changed(2))/(12*eps)
                worst = max(worst,abs(deriv-exact[i]))
    # Separate direct perturbation in the strength at fixed masses.
    lam = mod.h/mod.calibration()
    def slope(p):
        def changed(j):
            return mod.solve(p, mod.h/(lam+j*eps))
        return (changed(-2)-8*changed(-1)+8*changed(1)-changed(2))/(12*eps)
    dlam = slope(1.)/slope(0.)
    near(dlam,mod.binding_rate(1.,mod.solve(1.,mod.calibration())),2e-9,'binding')
    print('Direct coupling perturbation, normalized: %.11f'%dlam)
    check(worst<2.e-9,'mass response audit')
    print('Maximum mass derivative difference, 12 checks: %.4g'%worst)


def scan(density):
    out=[]
    for a in (.2,.5,.8):
        for B in (.005,.02):
            for c in (0.,1/6):
                for inv in (4,8,16,32,64):
                    model = Model(inv,c,density,a,1-a,B)
                    for P in (.35,1.):
                        E,C1,C2 = model.experiment(P)
                        M = model.M
                        Clam = model.binding_rate(P,E)
                        out.append(dict(m1=a,m2=1-a,B=B,c=c,inv_h=inv,P=P,
                            energy=E,charged=C1,neutral=C2,split=C1-C2,
                            dE_lattice=E-model.target(P),dE_continuum=E-sqrt(M*M+P*P),
                            dC1=C1-M/E,dC2=C2-M/E,binding_rate=Clam,dClam=Clam-M/E))
    return out


def log_test():
    # Proposed h^4 log(1/h) term. A separately implemented, centered grid
    # solves for the small mass-shell residual directly. Extra precision is
    # helpful for divided differences and may be absent on some platforms.
    from math import log
    x,w = roots_legendre(240)
    z,w = (x+1)/2,w/2
    b = z*(1-z)
    A = z*.2**2+(1-z)*.8**2-b*.98**2
    N = np.sum(w*b/A**2)/(4*pi)
    Nprime = 2*np.sum(w*b*b/A**3)/(4*pi)
    C = 9/(1024*pi)
    lim = np.array([-C/N,C*Nprime/N**2])
    print('Predicted log slopes divided by P^2: %.11g %.11g'%tuple(lim))
    ld = np.longdouble
    wide = np.finfo(ld).eps < 1e-18
    print('longdouble epsilon',np.finfo(ld).eps)
    def residual(inv,momentum):
        m1,m2,M,P = map(ld,('0.2','0.8','0.98',str(momentum)))
        pi_ld = np.arccos(ld(-1))
        density = 1024
        k = (np.arange(inv*density,dtype=ld)+ld('.5')-inv*density//2)*(2*pi_ld/density)
        def band(p,m):
            t = np.sin(p/(2*inv))
            return np.sqrt(m*m + (2*inv*t*(1+t*t/6))**2)
        def terms(p):
            a = band(p/2-k,m1)
            b = band(p/2+k,m2)
            return (1/a+1/b)/2,(a+b)**2-M*M-p*p
        f0,w0 = terms(ld(0))
        f,w = terms(P)
        shift = ld(0)
        for _ in range(5):
            slope = np.sum(f/(w-shift)**2)
            shift -= np.sum(f/(w-shift)-f0/w0)/slope
        resp = np.sum(f0/w0**2-f/(w-shift)**2)/np.sum(f/(w-shift)**2)
        return np.array([shift,resp],dtype=ld)*inv**4/(P*P)
    for P in [1.,.35]:
        prev = residual(8,P)
        for inv in ([16,32,64,128,256] if wide else [16,32]):
            vals = residual(inv,P)
            slopes = (vals-prev)/log(2)
            print('P=%.2f  1/%d to 1/%d  slopes/P^2: %.10g %.10g'%
                  (P,inv//2,inv,slopes[0],slopes[1]))
            prev = vals
        check(max(abs(slopes/lim-1)) < (0.004 if wide else 0.06),
              'late slope discrepancy, check numerical precision')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--csv',help='optional path for a new CSV. Will not overwrite.')
    args = parser.parse_args()
    m = Model()
    print('Reference case h=1/16, m1=.2, m2=.8, M=.98, P=1')
    print('Point band',m.target(1.),m.M/m.target(1.))
    old = m.old_models(1.)
    print('Old: energy C1 C2 group_speed g(P)')
    for name,row in old.items():
        print(name,*('%.11g'%x for x in row))
    for k,t in [('constant',(1.371191,.691867,.734697,.662940)),
                ('hop',(1.409451,.738939,.716763,.734513))]:
        for x,y in zip(old[k],t):
            near(x,y,5.01e-7,k)
    lim = contact_limit()
    print('Continuum fitted contact responses:',*('%.11g'%x for x in lim))
    check(max(abs(np.array(Model(64).old_models(1.)['fit'][1:3])-lim))<3.e-6,
          'fitted contact limit')
    print('New: energy C1 C2')
    for form,freeze in [('forward',False),('full',True),('full',False)]:
        print(form,'frozen' if freeze else 'varying',m.experiment(1.,form,freeze))
    derivative_audit(m)
    print('Bare scalar coupling, lattice and continuum:',
          m.h/m.calibration(),continuum(0.)[0])
    print('Breit Q, continuum F, reduced overlap and vertex at h=1/64')
    for Q in (0.,.2,.5,1.):
        ref = continuum(Q)[1]
        near(ref,continuum(Q,n=320)[1],3e-13,'triangle quadrature')
        overlap,V = Model(64).breit(Q)
        near(V,ref,1.e-8,'finite-pitch Breit limit')
        print('%4.2f  %.11f  %.11f  %.11f'%(Q,ref,overlap,V))
    print('Breit Q=.5, refinement of the two prescriptions')
    for inv in [4,8,16,32,64]:
        print('%3d  %.11f  %.11f'%(inv,*Model(inv).breit(.5)))
    log_test()
    lo,hi = scan(1024),scan(2048)
    maximum = max(abs(a[k]-b[k]) for a,b in zip(lo,hi)
                  for k in ('energy','charged','neutral','binding_rate'))
    check(maximum < 1.e-9,'quadrature refinement')
    print('Maximum change across 120 moving cases, two grids: %.4g'%maximum)
    print('c inv_h max|dE_lattice| max|split| max|C_i-M/E| example_split')
    for c in [0.,1/6]:
        for inv in [4,8,16,32,64]:
            t = [r for r in hi if r['inv_h']==inv and r['c']==c]
            check(len(t)==12,'grid')
            err=max(abs(r['dE_lattice']) for r in t)
            split=max(abs(r['split']) for r in t)
            mean=max(max(abs(r['dC1']),abs(r['dC2'])) for r in t)
            ex=next(r for r in t if r['m1']==.2 and r['B']==.02 and r['P']==1.)
            print('%.4f %3d %.7g %.7g %.7g %.7g'%(c,inv,err,split,mean,ex['split']))
    if args.csv:
        with open(args.csv,'x',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=hi[0].keys())
            writer.writeheader()
            writer.writerows(hi)
    print('Checks passed. Reduced scalar model only.')


if __name__=='__main__':
    main()

