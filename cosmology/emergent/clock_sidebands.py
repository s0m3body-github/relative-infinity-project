"""First variation in complex upper and lower Thirring sidebands."""
import math
import numpy as np
from scipy.integrate import solve_ivp


def driven(a, nu, k, fine=False):
    """Complex fractional centre rate for cos(nu t) cos(k x)."""
    s, w = math.sin(a), math.cos(a)
    if not (0 < a < math.pi/2 and 0 < nu < 1-w):
        raise ValueError("use positive frequency below the first free threshold")
    # Rotating components are U + (a+ exp(-i nu t) + conj(a-) exp(i nu t))/2
    # and V + (b+ exp(-i nu t) + conj(b-) exp(i nu t))/2.
    # Column order a+, b+, a-, b-. Each interval carries a fresh affine map.
    chunks, span, tolerance = (12, 3, 5e-14) if fine else (6, 4, 2e-12)
    size = 4*(chunks+1)
    system = np.zeros((size, size), complex)
    rhs = np.zeros(size, complex)
    system[0, :2] = system[1, 2:4] = [1, -1]
    eye = np.eye(4, dtype=complex)
    seed = np.column_stack((eye, np.zeros(4))).ravel()
    high, low = w+nu, w-nu

    def ode(x, vec):
        U = s/np.cosh(s*x-.5j*a)
        V = U.conjugate()
        D = U*V
        P, Q = 1-U*U, 1-V*V
        op = np.array([[-high-D, P, 0, -D], [Q, -high-D, -D, 0],
                       [0, -D, -low-D, Q], [-D, 0, P, -low-D]])
        out = op @ vec.reshape(4, 5)
        out[:, 4] += math.cos(k*x)*np.array([V, U, U, V])
        out[[0, 3]] *= -1j
        out[[1, 2]] *= 1j
        return out.ravel()

    for i in range(chunks):
        sol = solve_ivp(ode, (i*span/s, (i+1)*span/s), seed, method="DOP853",
                        rtol=tolerance, atol=tolerance/10)
        if not sol.success:
            raise ArithmeticError(sol.message)
        step = sol.y[:, -1].reshape(4, 5)
        j = 4*i
        system[j+2:j+6, j:j+8] = np.column_stack((-step[:, :4], eye))
        rhs[j+2:j+6] = step[:, 4]
    # The free decaying modes of the two opposite sidebands at the outer cut.
    system[-2, -4:-2] = [high-1j*math.sqrt(1-high**2), -1]
    system[-1, -2:] = [low+1j*math.sqrt(1-low**2), -1]
    up, vp, um, vm = np.linalg.solve(system, rhs)[:4]
    return complex(nu*(up+vp-um-vm)/(4*w*(s/math.cos(a/2))))


def extrapolate(values, frequencies):
    """Constant term of the interpolant in squared frequency."""
    return math.fsum(y*math.prod(v*v/(v*v-u*u) for v in frequencies if v != u)
                     for u, y in zip(frequencies, values))


def trial(part, fine):
    def pair(angle, nu, k):
        return driven(angle, nu, k, fine)-driven(.60, nu, k, fine)

    if part == "diagonal":
        values = {f"{a}/{k}": driven(a, k, k, fine)
                  for a in (.60, .85, 1.29877495384, 1.30) for k in (.02, .04, .08, .16)}
    elif part.startswith("uniform"):
        # The implicit angle here is rounded once to binary64.
        nus = [j/(200 if part == "uniform-half" else 100) for j in range(2, 7)]
        values = {str(nu): pair(1.2987749538375277, nu, 0.) for nu in nus}
    else:
        k = float(part)
        values = {name: pair(a, r*k, k) for name, a, r in (
            ("target", 1.29877495384, .2659597554), ("lower", 1.29877495384, .24),
            ("upper", 1.29877495384, .29), ("ordinary", .85, .2659597554),
            ("near", 1.30, .2659597554))}
    out = dict(values={k: v.real for k, v in values.items()},
               leakage=max(abs(v.imag) for v in values.values()), flags=[])
    if part.startswith("uniform"):
        out["fourth"] = extrapolate([v.real/nu**4 for v, nu in zip(values.values(), nus)], nus)
    return out
