"""Discrete work and impulse at every update, including the two Dirichlet walls."""
import math
import numpy as np
from scipy.fft import dst
from . import maps
from ..tube.evolve import njit


def _local(old,now,static,trap,co,si,cs,sn,dt,n,J,previous):
    work,magnet,light,wall = 0.,0.,0.,0.
    V = previous.copy()
    for t in range(len(cs)):
        left = 0.
        for j in range(len(static)):
            v = static[j]+co[j]*cs[t]+si[j]*sn[t]
            d,d0,l = 0.,0.,0.
            for k in range(old.shape[1]):
                z = now[j+1,k]
                d += (old[j+1,k].conjugate()*z).real
                d0 += z.real*z.real+z.imag*z.imag
                l += (now[j,k].conjugate()*z).real
                old[j+1,k] += 2j*dt*(J*(now[j,k]+now[j+2,k])-(v+2*J)*z)
            work += d*(v-V[j])
            V[j] = v
            if j:
                trap_step = trap[j-1]-trap[j]
                magnet += trap_step*l
                light += (left-v-trap_step)*l
            if j==0:
                wall += d0
            elif j==len(static)-1:
                wall -= d0
            left = v
        old,now = now,old
    return V,work,dt*n*magnet,dt*n*light,dt*n*J*wall


def _half(psi,V,prev,trap,h,n,first):
    # For one potential kick the exact integral of the link coherence is
    # l * exp(i a/2) * sinc(a/2), a = h*(V_left - V_right).
    work,magnet,light,p = 0.,0.,0.,0.
    f = np.exp((-1j*h)*V)
    m = np.empty(len(V))
    s = np.empty(len(V))
    for j in range(1,len(V)):
        a = .5*h*(V[j-1]-V[j])
        sinc = math.sin(a)/a if a!=0 else 1.
        m[j] = math.cos(a)*sinc
        s[j] = -math.sin(a)*sinc
    for k in range(psi.shape[0]):
        last = 0.j
        for j in range(psi.shape[1]):
            z = psi[k,j]
            if first:
                work += (V[j]-prev[j])*(z.real*z.real+z.imag*z.imag)
            if j:
                l = last.conjugate()*z
                avg = l.real*m[j]+l.imag*s[j]
                trap_step = trap[j-1]-trap[j]
                magnet += trap_step*avg
                light += (V[j-1]-V[j]-trap_step)*avg
                p += l.imag
            last = z
            psi[k,j] = z*f[j]
    return work,n*h*magnet,n*h*light,n*p


local = njit(_local) if njit is not None else _local
half = njit(_half) if njit is not None else _half


def advance(z,a,b,duration,elapsed,noise,previous,endpoint):
    N = round(duration/z["tick"])
    n,J = z["n"],z["J"]
    phi = 2*np.pi*maps.phase(a,b,elapsed,duration,N*z["L"],noise)
    depth = z["depths"][1]
    static = z["static"]-depth/2
    co = -.5*depth*np.cos(2*np.pi*z["x"])
    si = -.5*depth*np.sin(2*np.pi*z["x"])
    end,work,t,o,w = local(z["old"],z["now"],static,z["trap"],co,si,
        np.cos(phi),np.sin(phi),z["dt"],n,J,previous)
    rho = np.einsum("ij,ij->i",z["old"][1:-1].conj(),z["now"][1:-1]).real
    result = {"local":(work+rho@(endpoint-end),np.array([t,o,w]))}
    psi = z["wave"]
    prev = previous
    impulses = np.zeros(3)
    work = 0.
    phi = 2*np.pi*maps.phase(a,b,elapsed,duration,N*z["R"],noise)
    for c,s in zip(np.cos(phi),np.sin(phi)):
        V = static+c*co+s*si
        dw,t,o,p = half(psi,V,prev,z["trap"],.5*z["dtw"],n,True)
        psi = dst(psi,type=1,norm="ortho",overwrite_x=True)
        psi *= z["kin"]
        psi = dst(psi,type=1,norm="ortho",overwrite_x=True)
        _,t2,o2,p2 = half(psi,V,V,z["trap"],.5*z["dtw"],n,False)
        # The free Dirichlet propagator exchanges momentum with the walls only.
        impulses += (t+t2,o+o2,p2-(p+t+o))
        work += dw
        prev = V
    z["wave"] = psi
    result["wave"] = (work+(endpoint-prev)@np.sum(abs(psi)**2,axis=0),impulses)
    return result
