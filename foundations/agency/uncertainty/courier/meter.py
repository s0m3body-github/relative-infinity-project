"""Physical visits in dense amplitudes, with body zero the least significant bit."""
from functools import lru_cache
import numpy as np
from quantum.energy_exchange.assembly.memory.transfer import dependence as spin, channel
from . import access

EYE = np.eye(32,dtype=complex)


@lru_cache(None)
def matrix(i,a):
    return channel.place(channel.P[a],[4-i],5)


@lru_cache(None)
def travel(n):
    return np.linalg.matrix_power(spin.lap(),n)


def branch(touches,duration=12):
    """Amplitude on one branch of the apparatus. Visit the particle on site."""
    u,t = EYE,0
    for lap,i,axis in sorted(touches):
        u = matrix(i,axis) @ (travel(lap-t) @ u)
        t = lap
    return travel(duration-t) @ u


def relative(touches):
    return travel(12).conj().T @ branch(touches)


def phase(unitary,axis):
    return np.vdot(matrix(0,axis),unitary)/32


def contrast(body,axis,seq):
    return abs(phase(relative([(t,body,p) for t,p in seq]),axis))


def feed(body,axis,ops,rotate):
    """Even/odd sector difference and sum. Each measurement has both outcomes."""
    initial = matrix(0,axis)/32
    signed = total = initial
    t = 0
    for lap,letter,method in ops:
        u = travel(lap-t)
        t = lap
        p = matrix(body,letter)
        signed,total = spin.propagate(u,signed),spin.propagate(u,total)
        if rotate and method=="turn":
            g = (EYE-1j*p)/np.sqrt(2)
            signed,total = spin.propagate(g,signed),spin.propagate(g,total)
        else:
            signed = (p@signed+signed@p)/2
            total = (total+p@total@p)/2
    gain = float(np.trace(signed).real)
    returned = np.vdot(matrix(0,axis),spin.propagate(travel(12-t),total)).real
    return gain,float((1+returned)/2)


def check(body,axis,seq):
    taps = [(t,body,p) for t,p in seq]
    u0,u1 = travel(12),branch(taps)
    ref = matrix(0,axis)
    rel = u0.conj().T @ u1
    angle = int(round(np.angle(phase(rel,axis))/(np.pi/2)))%4
    correction = 1j**(-angle)
    # Both arms of a single meter initialized in +X, with a final phase plate.
    joint = np.vstack((u0,correction*u1))/np.sqrt(2)
    err = np.linalg.norm(correction*rel-ref)
    prob,damage = [],[]
    for h in (0,1):
        rho = (EYE+(-1)**h*ref)/32
        state = spin.propagate(joint,rho)
        meter = np.trace(state.reshape(2,32,2,32),axis1=1,axis2=3)
        expected = (channel.I+(-1)**h*channel.X)/2
        prob.append(float(np.trace(expected@meter).real))
        # Losing the phase at any point between conditional contacts is
        # equivalent to deleting the two off-diagonal blocks at readout.
        damage.append(float(np.trace(expected@np.diag(np.diag(meter))).real))
        err = max(err,np.linalg.norm(state-np.kron(expected,spin.propagate(u0,rho))))
    back = (spin.propagate(u0,spin.prepare())+spin.propagate(u1,spin.prepare()))/2
    bell = spin.record(back)["overlap"]
    ops = access.operations(body,seq)
    gain,restored = feed(body,axis,ops,True)
    plain,passive = feed(body,axis,ops,False)
    err = max(err,abs(bell-.5),abs(abs(gain)-1),abs(min(damage)-.5))
    return dict(angle=angle,coherent=min(prob),bell=bell,damaged=max(damage),
                mixed=float((1+abs(gain))/2),read_sign=int(round(gain)),
                mixed_return=restored,plain=float((1+abs(plain))/2),plain_return=passive,
                skipped=[float(abs(phase(relative(taps[:j]+taps[j+1:]),axis))) for j in range(len(taps))],
                error=float(err),flags=[] if err<1e-10 else ["state"])
