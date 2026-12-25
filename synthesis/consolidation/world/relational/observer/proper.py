"""Check the principal wave pair without the null-time or spin equations.

Integrate the two complex register modes themselves. Evolve in proper time
and recover the face momentum from radiation balance. Only one write port
is active. The other starts at zero and obeys a homogeneous equation.
"""
from cmath import exp
from math import hypot, pi, sin, sqrt
import numpy as np
from scipy.integrate import solve_ivp


def check(sign,reference):
    strengths = (sqrt(2.),sqrt(.3))

    def local(y):
        a,b,q1,p1,qr,pr = y[:6]
        c = abs(a)**2-abs(b)**2
        s,j = (2*a.conjugate()*b).real,(2*a.conjugate()*b).imag
        u,v = .5*(abs(q1)**2+abs(p1)**2),.5*(abs(qr)**2+abs(pr)**2)
        d1,dr = 1+sign*40*j,1+50*c
        extra = d1*u+dr*v
        k,r,w = y[8:].real.reshape(3,2).sum(axis=1)
        p = k+r-w
        e = hypot(1+extra,p)
        return (e+p)/(1+extra),u,v,d1,dr,c,s,j,extra,e,p,k,r,w

    def signal(t,width,k,freq):
        if not 0<t<width:
            return 0j
        return sqrt(8*k/(3*width))*sin(t*pi/width)**2*exp(-1j*freq*t)

    def rhs(t,y):
        a,b,q1,p1,qr,pr = y[:6]
        h,u,v,d1,dr = local(y)[:5]
        label = y[6].real
        z = np.zeros_like(y)
        z[0] = -sign*40*u*b-50j*v*a
        z[1] = sign*40*u*a+50j*v*b
        z[6:8] = 1/h,(h-1/h)/2
        drives = (signal(label-16,48,.01,1.),signal(label-320,384,.001,.51))
        for i,(q,p,beta) in enumerate(((q1,p1,d1),(qr,pr,dr))):
            lam,f = strengths[i],drives[i]
            velocity = beta*p
            outgoing = velocity*lam/2
            z[2+2*i:4+2*i] = velocity,-beta*q-lam*(f/h+outgoing)
            z[8+i],z[10+i],z[12+i] = abs(f)**2/h,abs(outgoing)**2/h,abs(f+h*outgoing)**2/h
        return z

    def stop(label):
        def event(t,y):
            return y[6].real-label
        return event

    y = np.zeros(14,complex)
    y[:2] = sqrt(.005)
    sol = solve_ivp(rhs,(0.,1500.),y,method="DOP853",rtol=2.e-12,atol=2.e-15,
                    max_step=.35,events=[stop(256.),stop(1344.)])
    if not sol.success or any(len(times)!=1 for times in sol.t_events):
        raise ArithmeticError("unreached cuts")
    errors,result = {},{}
    for idx,cut in enumerate(("quiet","end")):
        y = sol.y_events[idx][0]
        h,u,v,d1,dr,c,s,j,extra,e,p,k,r,w = local(y)
        expected = reference["states"][cut]
        result[cut] = dict(proper=sol.t_events[idx][0],x=y[7].real,energy=e,momentum=p,
                           excitation=extra,C=c/.01,S=s/.01,J=j/.01)
        errors[cut] = max(abs(val-expected[key]) for key,val in result[cut].items())
        errors[cut+"_balance"] = abs(e-1-k+r+w)/.011
    fraction = y[11].real/.001
    errors["return_fraction"] = abs(fraction-reference["fraction"])
    return dict(result=result,errors=errors,fraction=fraction,
                flags=[key for key,err in errors.items() if not err<1.e-7])
