"""Evolve all ten staggered field components and both material coordinates."""
from math import sqrt, tau
import numpy as np
from .. import combined as c, links, release as r
from . import turn as t

NORMALS = dict(axis=(0,0,1), face=(1,1,0), body=(1,1,1), skew=(1,2,3))
PAIRS = ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
MULT = np.array([1.,1.,1.,2.,2.,2.])
ROT = np.array([[1.,-1.],[1.,1.]])/sqrt(2)
START = dict(still=4, forward=5, reverse=6)


def tensors(normal):
    k = np.array(NORMALS[normal], float)
    k /= np.linalg.norm(k)
    u = np.array([1.,0.,0.]) if normal == "axis" else np.cross(k,[0.,0.,1.])
    u /= np.linalg.norm(u)
    v = np.cross(k,u)
    basis = np.array([np.outer(u,u)-np.outer(v,v),np.outer(u,v)+np.outer(v,u)])/sqrt(2)
    d = np.diagonal(basis,axis1=1,axis2=2)
    H = d@d.T
    if normal in t.FRACTIONS:
        return basis, np.diag(H)
    h, U = np.linalg.eigh(H)
    U = U[:,::-1].copy()
    if np.linalg.det(U) < 0:
        U[:,1] *= -1
    return np.einsum("ba,bij->aij", U, basis), h[::-1]


def shift(f,i,placement):
    if placement == "old":
        return f
    if placement == "pair":
        return .5*(f+np.roll(f,-1,i))
    if placement == "four":
        return (9*(f+np.roll(f,-1,i))-np.roll(f,1,i)-np.roll(f,-2,i))/16
    raise ValueError(placement)


def divergence(z, tensor):
    # Packed channels are on axis 3. Axis 4, if present, labels the material pattern.
    def diff(j, i=None):
        k = j if i is None else PAIRS.index((min(i,j),max(i,j)))
        return len(z)*links.slope("common",z[:,:,:,k],j,i==j,c.ALPHA)
    if tensor:
        return np.stack([sum(diff(j,i) for j in range(3)) for i in range(3)],axis=3)
    return sum(diff(j) for j in range(3))


def source(n,w,shape,placement,basis):
    f = t.density(n,w,shape)
    s = np.empty((*f.shape,6,2))
    for k,(i,j) in enumerate(PAIRS):
        g = f if i==j else shift(shift(f,i,placement),j,placement)
        s[...,k,:] = g[...,None]*basis[:,i,j]
    b = divergence(s,True)
    return divergence(b,False), b, s


def lap(x):
    return sum(r.lap_i(x,i,c.ALPHA) for i in range(3))


def calibration(A,B,S):
    n = len(S)
    impulse = np.zeros((n,n,n))
    impulse[0,0,0] = 1.
    lam = np.fft.fftn(lap(impulse)).real
    lam[0,0,0] = np.inf
    def gram(x,y):
        return (x.reshape(-1,2).conj().T@y.reshape(-1,2)).real
    a = np.fft.fftn(A, axes=(0,1,2))
    b = np.fft.fftn(B, axes=(0,1,2))
    green = a/lam[...,None]
    c0 = .5*tau*gram(a,green)
    c1 = tau*(.5*gram(green,green)-2*gram(b,b/lam[...,None,None])-np.eye(2))
    contact = tau*n**3*gram(S,S*MULT[:,None])
    return c0, c1, contact


def peak(z):
    return float(np.max(np.abs(z)))


def trial(n,w,shape,placement,normal,step,launch):
    a = c.TIMES[step]
    dt = 1/(n*a)
    mass, omega = r.MASSES[0], r.OMEGA
    spring = mass*omega**2
    basis, h = tensors(normal)
    A,B,S = source(n,w,shape,placement,np.einsum("ba,bij->aij",ROT,basis))
    c0,c1,contact = calibration(A,B,S)
    inertia = mass*np.eye(2)-contact-c1
    if np.linalg.eigvalsh(inertia).min() <= 0:
        raise ArithmeticError("nonpositive inertia")
    now = np.zeros((n,n,n,10))
    old = now.copy()
    q0 = q = np.array([1.,0.])
    v = np.zeros(2)
    kick = mass*omega*np.array([0.,dict(still=0.,forward=1.,reverse=-1.)[launch]])
    path, J = [q], []
    energy, angular = 1., 0.
    work_error = torque_error = 0.
    residual, scale = np.zeros(2), np.zeros(2)
    adverse = dict(momentum=0.,early=0.,trace=0.,double=0.)
    def keep(label,z):
        x = float(z[np.argmax(abs(z))]/spring)
        if abs(x) > abs(adverse[label]):
            adverse[label] = x
    def check(i,x,y):
        residual[i] = max(residual[i],peak(x+y))
        scale[i] = max(scale[i],peak(x),peak(y))
    def contract(x,y):
        return tau*n**3*np.einsum("ij,i->j",x.reshape(-1,2),y.ravel())
    def emit(x,p):
        return np.einsum("...j,j->...",x,p)
    for tick in range(r.cycle_weights(n,a).shape[1]):
        acc = -lap(now)
        acc[...,0] += emit(A,q-q0)
        acc[...,1:4] -= emit(B,v)
        rho = .5*contract(A,now[...,0])
        dv = (now[...,1:4]-old[...,1:4])/dt
        dvnew = dv+dt*acc[...,1:4]
        mom = -2*contract(B,dvnew)
        stress = contract(S,acc[...,4:]*MULT)
        force = rho+mom+stress-c0@(q-q0)
        if tick == 0:
            force += kick/dt
        qdd = np.linalg.solve(inertia,force-spring*q)
        acc[...,4:] += emit(S,qdd)
        keep("momentum",-mom)
        keep("early",-2*contract(B,dv)-mom)
        keep("trace",rho)
        keep("double",c0@(q-q0)-c1@qdd)
        check(0,(now[...,0]-old[...,0])/dt,divergence(now[...,1:4],False))
        check(1,dvnew,divergence(now[...,4:],True))
        vnext = v+dt*qdd
        qnext = q+dt*vnext
        physical = force+(contact+c1)@qdd
        energy += dt*((vnext+v)@physical)/spring
        angular += dt*(q[0]*physical[1]-q[1]*physical[0])/(mass*omega)
        J.append((q[0]*vnext[1]-q[1]*vnext[0])/omega)
        work_error = max(work_error,abs(energy-q@qnext-vnext@vnext/omega**2))
        torque_error = max(torque_error,abs(angular-J[-1]))
        q,v = qnext,vnext
        path.append(q)
        old,now = now,2*now-old+dt**2*acc

    # Only now form the prediction from the orbit weights.
    lam,d,o = t.modes(n,w,shape,placement,c.ALPHA)
    modes = (lam,*(x*d+(1-x)*o for x in h))
    result = t.response(modes,n,a,mass,paths=True)
    j = START[launch]
    qp = result["q"][:,:,j]
    target = t.cross(qp[:-1],result["velocity"][:,:,j])/omega
    errors = dict(inertia=peak(inertia-ROT.T@np.diag(result["inertia"])@ROT)/mass,
                  path=peak(np.array(path)@ROT.T-qp), angular=peak(J-target),
                  work=float(work_error),torque=float(torque_error),
                  continuity=float(residual[0]/scale[0]),momentum=float(residual[1]/scale[1]),
                  energy=result["error"]["energy"], balance=result["error"]["torque"])
    return dict(errors=errors,adverse=adverse,h=h.tolist(),inertia=inertia.tolist(),
                peak_material_J=peak(J),signed_peak=float(J[np.argmax(np.abs(J))]),
                last=float(J[-1]),trajectory=np.array(path).tolist(),J=np.array(J).tolist())
