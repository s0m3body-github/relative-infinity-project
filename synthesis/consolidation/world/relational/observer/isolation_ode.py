"""Direct simultaneous Hamilton equations. No split flows or scattering inputs."""
from math import sin, cos, pi
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp


@njit
def rhs(t, state, mass, graph):
    y = state.reshape((len(mass), 6))
    f = np.zeros_like(y)
    for i in range(len(mass)):
        f[i,0] = y[i,1].real/mass[i]
    for e in range(len(graph)):
        kind,i,j,col = graph[e]
        r = (y[i,0]-y[j,0]).real
        if abs(r)>=1.:
            continue
        w = (1.+cos(pi*r))/2
        k = col+2
        if kind==0:
            c = abs(y[i,k])**2-abs(y[i,k+1])**2
            g = 2*(np.conj(y[j,k])*y[j,k+1]).imag
            h = pi*c*g/9
            a = pi*w/9
            f[i,k] -= 1j*a*g*y[i,k]
            f[i,k+1] += 1j*a*g*y[i,k+1]
            f[j,k] -= a*c*y[j,k+1]
            f[j,k+1] += a*c*y[j,k]
        elif kind==4:
            h = 0.
            for l in range(k,k+2):
                h += pi*(np.conj(y[j,l])*y[i,l]).imag
                f[i,l] += pi*w*y[j,l]/2
                f[j,l] -= pi*w*y[i,l]/2
        elif kind==3:
            h = 2*abs(y[i,k+1])**2/3
            f[i,k+1] -= 2j*w*y[i,k+1]/3
        else:
            raise ValueError("unmodelled link")
        impulse = pi*sin(pi*r)*h/2
        f[i,1] += impulse
        f[j,1] -= impulse
    return f.ravel()


def integrate(state, times):
    x,p,m,z,edges = state
    initial = np.column_stack((x,p,z)).ravel()
    result = solve_ivp(rhs, (0.,float(times[-1])), initial, args=(m,edges),
                       t_eval=times, method="DOP853", rtol=2.e-12, atol=2.e-14,
                       max_step=.08)
    if not result.success:
        raise ArithmeticError(result.message)
    return result.y.T.reshape((len(times),len(m),6))
