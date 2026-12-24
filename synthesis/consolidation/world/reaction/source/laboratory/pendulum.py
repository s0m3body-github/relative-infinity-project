"""Finite lead core and shell, six proof positions and the actual time weighting."""
from math import pi,tau
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from foundations.finite_math.two_body_echo import gradiometer as g
from . import field

WALL = .0064
LEAD = 11350.
ALUMINIUM = 2698.9


def mass(r):
    return 4*pi/3*(LEAD*(r-WALL)**3+ALUMINIUM*(r**3-(r-WALL)**3))


def balance():
    return dict(printed_kg=mass(.162),radius_kg=mass(.324),solid_max_printed_kg=4*pi/3*LEAD*.162**3,
                derived_m=brentq(lambda r: mass(r)-g.SOURCE_KG,WALL,1.))


def shell(n,inner,outer,density):
    u,w = leggauss(n)
    radius = inner+(u+1)*(outer-inner)/2
    r,t,v = np.meshgrid(radius,np.arange(2*n)*pi/n,u,indexing="ij")
    s = r*np.sqrt(1-v*v)
    x = np.column_stack(((s*np.cos(t)).ravel(),(s*np.sin(t)).ravel(),(r*v).ravel()))
    weight = np.einsum("i,j,k->ijk",w*radius**2,np.ones(2*n),w).ravel()
    return x,weight*(outer-inner)*density


def body(n,profile):
    if profile=="centre":
        return np.zeros((1,3)),np.ones(1)
    r = dict(printed=.162,radius=.324,derived=balance()["derived_m"])[profile]
    x,w = shell(n,0.,r-WALL,LEAD)
    y,v = shell(n,r-WALL,r,ALUMINIUM)
    weight = np.r_[w,v]
    return np.vstack([x,y]),weight/weight.sum()


def path(phases):
    u = tau*np.arange(phases)/phases
    k = np.sin(np.deg2rad(g.ANGLE_DEG)/2)
    a = 2*np.arcsin(k*np.cos(u))
    x = float(g.PIVOT_X)-float(g.ARM)*np.sin(a)
    z = float(g.PIVOT_Z)-float(g.ARM)*np.cos(a)
    dt = (1-(k*np.cos(u+pi/phases))**2)**-.5
    t = np.r_[0.,np.cumsum(dt)[:-1]]/dt.sum()
    w = np.sqrt(2)*np.cos(tau*t)/np.sqrt(1-(k*np.cos(u))**2)/dt.sum()
    return np.column_stack((x,0*x,z)),w


def detector(shape):
    s = float(g.BASELINE)/2
    if shape=="half":
        s /= 2
    if shape=="ball":
        point,weight = shell(5,0.,.0445,1.)
    elif shape=="housing":
        u,w = leggauss(5)
        r,t,z = np.meshgrid(.051*np.sqrt((u+1)/2),np.arange(10)*pi/5,.0445*u,indexing="ij")
        point = np.column_stack(((r*np.cos(t)).ravel(),(r*np.sin(t)).ravel(),z.ravel()))
        weight = np.einsum("i,j,k->ijk",w,np.ones(10),w).ravel()
    else:
        point,weight = np.zeros((1,3)),np.ones(1)
    weight /= weight.sum()
    sites,readout = [],[]
    for j in range(3):
        q = tau*j/3
        a = np.array([-np.sqrt(2/3)*np.cos(q),np.sqrt(2/3)*np.sin(q),1/np.sqrt(3)])
        b = np.array([np.sin(q),np.cos(q),0.])
        offsets = point@np.array([b,np.cross(a,b),a])
        for sign in (-1,1):
            sites.append(offsets+sign*s*a)
            readout.append(weight[:,None]*sign*a/(2*s))
    return np.vstack(sites),np.vstack(readout)


def measure(f,pitch,order,frame="base",profile="derived",shape="full",n=5,phases=96):
    R,offset = field.frame(frame)
    pos,project = path(phases)
    volume,w = body(n,profile)
    sites,weight = detector(shape)
    receiver = (sites@R.T)/pitch+offset
    source = ((pos[:,None,:]+volume).reshape(-1,3)@R.T)/pitch+offset
    readout = weight@R.T
    force = sum(field.response(f,receiver,readout[:,i],source,i,order) for i in range(3))
    signal = force.reshape(phases,-1)@w
    return float((project@signal)*g.G*g.SOURCE_KG*1.e12/pitch**2)


def reading(prediction):
    v = g.MEASUREMENT
    obs = 1000*sum(v["stable_axis_after_gyro_E"].values())/2
    tol = 1000*v["total_2sigma_E"]
    ref = g.prediction()["full_E"]*1000
    return dict(observed=obs,two_sigma=tol,prediction=prediction,residual=prediction-obs,
                passed=abs(prediction-obs)<=tol,reference=ref,standard_residual=ref-obs,
                standard_passed=abs(ref-obs)<=tol,authors=1000*v["authors_baseline_E"],
                after_subtraction=1000*v["authors_corrected_divergence_E"])
